// Evaluate every public ttH_Nf function at one rational point using PentagonFunctions++ v5.0.1.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <exception>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "Constants.h"
#include "FunctionID.h"
#include "Kin.h"
#include "ThreadPool/ThreadPool.h"

using Clock = std::chrono::steady_clock;
using namespace PentagonFunctions;
constexpr auto family = KinType::ttH;

static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

template<class T> T rational(const std::string& s) {
    const auto split = s.find('/');
    const T numerator = stof<T>(s.substr(0, split));
    return split == std::string::npos ? numerator : numerator / stof<T>(s.substr(split + 1));
}

template<class T> Kin<T, family> chart(char** args) {
    std::array<T, 7> point;
    for (size_t i = 0; i < point.size(); ++i) point[i] = rational<T>(args[i]);
    if (!(point[5] > T(0) && point[6] > T(0) && point[6] < T(4) * point[5]))
        throw std::domain_error("Outside the published domain 0 < q^2 < 4 mt^2");
    return Kin<T, family>(point);
}

template<class T> void run(int workers, int repeats, bool profile, char** args, int total_points) {
    using Complex = std::complex<T>;
    const auto overall = Clock::now();
    auto start = Clock::now();
    const auto k = chart<T>(args);
    std::cout << "TIME chart " << elapsed(start) << '\n';
    std::cout << std::scientific << std::setprecision(std::numeric_limits<T>::digits10 + 2);
    for (size_t i = 0; i < k.roots.size(); ++i)
        std::cout << "ROOT " << i << ' ' << k.roots[i].real() << ' ' << k.roots[i].imag() << '\n';
    start = Clock::now();
    std::vector<std::pair<int,int>> ids;
    std::vector<FunctionObjectType<T, family>> functions;
    const std::array<int,4> maxima{7, 18, 69, 119};
    for (int w = 1; w <= 4; ++w) {
        for (int j = 1; j <= maxima[w-1]; ++j) {
            if (w == 2 && (j == 1 || j == 4)) continue;
            ids.emplace_back(w, j);
            functions.push_back(FunID<family>{w,j}.template get_evaluator<T>());
        }
    }
    std::cout << "TIME setup " << elapsed(start) << '\n';
    start = Clock::now();
    ThreadPool pool(workers);
    std::cout << "TIME thread_pool " << elapsed(start) << '\n';
    std::vector<Complex> first;
    auto evaluate = [&](const Kin<T, family>& point, int weight) {
        std::vector<std::future<Complex>> futures;
        for (size_t i = 0; i < ids.size(); ++i) {
            if (weight == 0 || ids[i].first == weight)
                futures.push_back(pool.enqueue(functions[i], point));
        }
        std::vector<Complex> values;
        for (auto& f : futures) values.push_back(f.get());
        return values;
    };
    auto compare = [&](const std::vector<Complex>& values, size_t offset, const std::string& label) {
        using std::abs;
        T worst(0);
        size_t where = offset;
        for (size_t i = 0; i < values.size(); ++i) {
            T difference = abs(values[i] - first[offset+i]) / std::max(T(1), abs(first[offset+i]));
            if (difference > worst) { worst = difference; where = offset+i; }
        }
        std::cout << "REPEAT " << label << ' ' << ids[where].first << ' ' << ids[where].second << ' ' << worst << '\n';
    };
    for (int repeat = 0; repeat < repeats; ++repeat) {
        start = Clock::now();
        auto values = evaluate(k, 0);
        std::cout << "TIME full_" << repeat << ' ' << elapsed(start) << '\n';
        if (repeat == 0) first = std::move(values);
        else compare(values, 0, "all_"+std::to_string(repeat));
    }
    if (profile) {
        size_t offset = 0;
        for (int w = 1; w <= 4; ++w) {
            start = Clock::now();
            auto values = evaluate(k, w);
            std::cout << "TIME weight_" << w << ' ' << elapsed(start) << '\n';
            compare(values, offset, "weight_"+std::to_string(w));
            offset += values.size();
        }
    }
    for (size_t i = 0; i < ids.size(); ++i) {
        std::cout << "F " << ids[i].first << ' ' << ids[i].second << ' '
                  << first[i].real() << ' ' << first[i].imag() << '\n';
    }
    // Other points reuse the allocated evaluators and worker pool inside this process.
    for (int n = 1; n < total_points; ++n) {
        start = Clock::now();
        const auto next = chart<T>(args + 7*n);
        std::cout << "NEXT_TIME " << n << " chart " << elapsed(start) << '\n';
        start = Clock::now();
        const auto values = evaluate(next, 0);
        std::cout << "NEXT_TIME " << n << " full " << elapsed(start) << '\n';
        for (size_t i = 0; i < ids.size(); ++i)
            std::cout << "NEXT_F " << n << ' ' << ids[i].first << ' ' << ids[i].second
                      << ' ' << values[i].real() << ' ' << values[i].imag() << '\n';
    }
    std::cout << "TIME overall " << elapsed(overall) << '\n';
}

int main(int argc, char** argv) {
    if (argc < 12 || (argc-5) % 7 != 0) {
        std::cerr << "evaluate dp|dd|qd workers repeats profile(0|1) v12 v23 v34 v45 v15 mt2 q2 [more seven-vectors...]\n";
        return 2;
    }
    try {
        const std::string precision = argv[1];
        int workers = std::stoi(argv[2]), repeats = std::stoi(argv[3]);
        bool profile = std::stoi(argv[4]) != 0;
        if (workers < 1 || repeats < 1) throw std::invalid_argument("Positive workers and repeats required");
        if (precision == "dp") run<double>(workers, repeats, profile, argv+5, (argc-5)/7);
#ifdef PENTAGON_FUNCTIONS_HIGH_PRECISION_ENABLED
        else if (precision == "dd") run<dd_real>(workers, repeats, profile, argv+5, (argc-5)/7);
        else if (precision == "qd") run<qd_real>(workers, repeats, profile, argv+5, (argc-5)/7);
#endif
        else throw std::invalid_argument("Requested precision is unavailable in this build");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
