// Inspect the official geometric path from equation 64. This has no function-integration timer.
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#include "PhaseSpacePath.h"

int main(int argc, char** argv) {
    if (argc != 8) return 2;
    try {
        std::array<double, 7> input;
        for (size_t i = 0; i < input.size(); ++i) {
            const std::string value(argv[i+1]);
            const auto slash = value.find('/');
            input[i] = std::stod(value.substr(0, slash));
            if (slash != std::string::npos) input[i] /= std::stod(value.substr(slash+1));
        }
        if (!(input[5] > 0 && input[6] > 0 && input[6] < 4*input[5]))
            throw std::domain_error("Outside the published mass range");
        const std::array<double, 7> base{100000, 100000, -150000, 570000, -170000, 29584, 15625};
        const PentagonFunctions::PhaseSpacePath<PentagonFunctions::KinType::ttH, double> path(base, input);
        std::cout << path.path_points.size()-1;
        for (const int branch : path.branch_choice) std::cout << ' ' << branch;
        std::cout << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
