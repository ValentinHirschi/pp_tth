// Independent modular Laporta reducer for the sector-220 review (written from scratch for this review;
// shares no code with RustRed / reduction/cluster / reduction/sector220_rank5).
//
// Input (stdin, whitespace separated, all coefficients already reduced mod p by gen.py):
//   p nslots nops
//   per op: dterm, then nslots rows of (mu0 mu1 .. mu_nslots)
//       IBP(op, a) = dterm*I(a) + sum_j (-a_j) [ mu0_j I(a+e_j) + sum_m mu_jm I(a+e_j-e_m) ]
//   topmask cutmask
//   nsector_boxes ; per box: sectormask maxdots maxrank   (seeds of sector T with these bounds)
//   ntargets ; per target: nslots exponents
// Integrals whose positive set does not contain cutmask vanish (cut). Output: reduction of each target
// onto the integrals left without a pivot ("masters").
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::io::{self, Read, Write};

static mut P: u64 = 0;
#[inline]
fn pm() -> u64 { unsafe { P } }
#[inline]
fn mulm(a: u64, b: u64) -> u64 { ((a as u128 * b as u128) % (pm() as u128)) as u64 }
#[inline]
fn addm(a: u64, b: u64) -> u64 { let s = a + b; if s >= pm() { s - pm() } else { s } }
fn powm(mut a: u64, mut e: u64) -> u64 { let mut r = 1u64; while e > 0 { if e & 1 == 1 { r = mulm(r, a); } a = mulm(a, a); e >>= 1; } r }
fn invm(a: u64) -> u64 { assert!(a != 0); powm(a, pm() - 2) }

const OFF: i64 = 16;
fn pack(e: &[i64]) -> u64 { let mut k = 0u64; for (i, &x) in e.iter().enumerate() { assert!(x + OFF >= 0 && x + OFF < 32); k |= ((x + OFF) as u64) << (5 * i); } k }
fn unpack(k: u64, n: usize) -> Vec<i64> { (0..n).map(|i| ((k >> (5 * i)) & 31) as i64 - OFF).collect() }
fn sector(e: &[i64]) -> u32 { let mut s = 0u32; for (i, &x) in e.iter().enumerate() { if x > 0 { s |= 1 << i; } } s }
// complexity key: lines, sector, r (sum of positive powers), s (sum of numerator powers), lexicographic
fn okey(e: &[i64]) -> (u32, u32, i64, i64, Vec<i64>) {
    let sec = sector(e);
    let r: i64 = e.iter().filter(|&&x| x > 0).sum();
    let s: i64 = -e.iter().filter(|&&x| x < 0).sum::<i64>();
    (sec.count_ones(), sec, r, s, e.to_vec())
}

struct Op { d: u64, mu0: Vec<u64>, mu: Vec<Vec<u64>> }

fn ibp(op: &Op, a: &[i64], cut: u32, out: &mut Vec<(u64, u64)>) {
    out.clear();
    let n = a.len();
    let mut push = |e: &Vec<i64>, c: u64, out: &mut Vec<(u64, u64)>| {
        if c == 0 { return; }
        if sector(e) & cut != cut { return; }
        out.push((pack(e), c));
    };
    if op.d != 0 { push(&a.to_vec(), op.d, out); }
    for j in 0..n {
        if a[j] == 0 { continue; }
        let f = (((-(a[j] as i128)).rem_euclid(pm() as i128)) as u64) % pm();
        let mut b = a.to_vec(); b[j] += 1;
        push(&b, mulm(f, op.mu0[j]), out);
        for m in 0..n {
            if op.mu[j][m] == 0 { continue; }
            let mut c = b.clone(); c[m] -= 1;
            push(&c, mulm(f, op.mu[j][m]), out);
        }
    }
    // combine duplicates
    out.sort_unstable_by_key(|x| x.0);
    let mut w = 0usize;
    for i in 0..out.len() {
        if w > 0 && out[w - 1].0 == out[i].0 { out[w - 1].1 = addm(out[w - 1].1, out[i].1); } else { out[w] = out[i]; w += 1; }
    }
    out.truncate(w);
    out.retain(|x| x.1 != 0);
}

fn compositions(n: usize, total: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
    if cur.len() == n { out.push(cur.clone()); return; }
    let used: i64 = cur.iter().sum();
    for x in 0..=(total - used) { cur.push(x); compositions(n, total, cur, out); cur.pop(); }
}

fn main() {
    let mut s = String::new(); io::stdin().read_to_string(&mut s).unwrap();
    let mut it = s.split_whitespace().map(|x| x.parse::<i128>().unwrap());
    let p = it.next().unwrap() as u64; unsafe { P = p; }
    let n = it.next().unwrap() as usize; let nops = it.next().unwrap() as usize;
    let mut ops = vec![];
    for _ in 0..nops {
        let d = it.next().unwrap() as u64;
        let mut mu0 = vec![]; let mut mu = vec![];
        for _ in 0..n { mu0.push(it.next().unwrap() as u64); mu.push((0..n).map(|_| it.next().unwrap() as u64).collect::<Vec<_>>()); }
        ops.push(Op { d, mu0, mu });
    }
    let top = it.next().unwrap() as u32; let cut = it.next().unwrap() as u32;
    let nbox = it.next().unwrap() as usize;
    let mut boxes = vec![];
    for _ in 0..nbox { boxes.push((it.next().unwrap() as u32, it.next().unwrap() as i64, it.next().unwrap() as i64)); }
    let nt = it.next().unwrap() as usize;
    let targets: Vec<Vec<i64>> = (0..nt).map(|_| (0..n).map(|_| it.next().unwrap() as i64).collect()).collect();
    let t0 = std::time::Instant::now();
    // seeds
    let mut seeds: Vec<Vec<i64>> = vec![];
    for &(sec, md, mr) in &boxes {
        assert!(sec & top == sec && sec & cut == cut);
        let lines: Vec<usize> = (0..n).filter(|&i| sec >> i & 1 == 1).collect();
        let isps: Vec<usize> = (0..n).filter(|&i| sec >> i & 1 == 0).collect();
        let mut dl = vec![]; compositions(lines.len(), md, &mut vec![], &mut dl);
        let mut nl = vec![]; compositions(isps.len(), mr, &mut vec![], &mut nl);
        for d in &dl { for r in &nl {
            let mut e = vec![0i64; n];
            for (k, &i) in lines.iter().enumerate() { e[i] = 1 + d[k]; }
            for (k, &i) in isps.iter().enumerate() { e[i] = -r[k]; }
            seeds.push(e);
        } }
    }
    seeds.sort_by(|a, b| okey(a).cmp(&okey(b)));
    seeds.dedup();
    eprintln!("seeds {} equations {}", seeds.len(), seeds.len() * nops);
    // pass 1: integrals
    let mut set: HashSet<u64> = HashSet::new();
    let mut buf = vec![];
    for a in &seeds { for op in &ops { ibp(op, a, cut, &mut buf); for &(k, _) in &buf { set.insert(k); } } }
    for t in &targets { if sector(t) & cut == cut { set.insert(pack(t)); } }
    let mut ints: Vec<u64> = set.into_iter().collect();
    let keys: HashMap<u64, (u32, u32, i64, i64, Vec<i64>)> = ints.iter().map(|&k| (k, okey(&unpack(k, n)))).collect();
    ints.sort_by(|a, b| keys[a].cmp(&keys[b]));
    drop(keys);
    let id: HashMap<u64, u32> = ints.iter().enumerate().map(|(i, &k)| (k, i as u32)).collect();
    let ni = ints.len();
    eprintln!("integrals {} ({:.1}s)", ni, t0.elapsed().as_secs_f64());
    // pass 2: elimination (rows: lead implicit with coefficient 1; rest sorted descending)
    let mut piv: Vec<Option<Box<[(u32, u64)]>>> = (0..ni).map(|_| None).collect();
    let mut acc = vec![0u64; ni]; let mut mark = vec![false; ni];
    let mut heap: BinaryHeap<u32> = BinaryHeap::new();
    let (mut npiv, mut nred, mut nnz) = (0usize, 0usize, 0usize);
    for (si, a) in seeds.iter().enumerate() {
        for op in &ops {
            ibp(op, a, cut, &mut buf);
            if buf.is_empty() { nred += 1; continue; }
            heap.clear();
            for &(k, c) in &buf { let i = id[&k] as usize; mark[i] = true; acc[i] = c; heap.push(i as u32); }
            let mut done = false;
            while let Some(t) = heap.pop() {
                let t = t as usize; mark[t] = false; let c = acc[t]; acc[t] = 0;
                if c == 0 { continue; }
                if let Some(row) = &piv[t] {
                    let f = p - c;
                    for &(j, cj) in row.iter() { let j = j as usize; let v = mulm(f, cj); if !mark[j] { mark[j] = true; acc[j] = v; heap.push(j as u32); } else { acc[j] = addm(acc[j], v); } }
                } else {
                    let ic = invm(c);
                    let mut rest: Vec<(u32, u64)> = Vec::with_capacity(heap.len());
                    while let Some(j) = heap.pop() { let j = j as usize; mark[j] = false; if acc[j] != 0 { rest.push((j as u32, mulm(acc[j], ic))); } acc[j] = 0; }
                    nnz += rest.len(); npiv += 1;
                    piv[t] = Some(rest.into_boxed_slice()); done = true; break;
                }
            }
            if !done { nred += 1; }
        }
        if si % 20000 == 0 { eprintln!("  seed {}/{} pivots {} redundant {} nnz {} ({:.1}s)", si, seeds.len(), npiv, nred, nnz, t0.elapsed().as_secs_f64()); }
    }
    eprintln!("pivots {} redundant {} nnz {} ({:.1}s)", npiv, nred, nnz, t0.elapsed().as_secs_f64());
    // reachable pivots from targets
    let mut need = vec![false; ni]; let mut stack: Vec<usize> = vec![];
    for t in &targets { if let Some(&i) = id.get(&pack(t)) { if !need[i as usize] { need[i as usize] = true; stack.push(i as usize); } } }
    while let Some(i) = stack.pop() { if let Some(row) = &piv[i] { for &(j, _) in row.iter() { let j = j as usize; if !need[j] { need[j] = true; stack.push(j); } } } }
    // back substitution in ascending order
    let mut red: Vec<Option<Vec<(u32, u64)>>> = (0..ni).map(|_| None).collect();
    let mut tmp: HashMap<u32, u64> = HashMap::new();
    let mut maxlen = 0usize;
    for i in 0..ni {
        if !need[i] { continue; }
        match &piv[i] {
            None => { red[i] = Some(vec![(i as u32, 1)]); }
            Some(row) => {
                tmp.clear();
                for &(j, cj) in row.iter() {
                    let f = p - cj; // I_i = - sum cj I_j
                    for &(m, cm) in red[j as usize].as_ref().unwrap().iter() { let e = tmp.entry(m).or_insert(0); *e = addm(*e, mulm(f, cm)); }
                }
                let mut v: Vec<(u32, u64)> = tmp.iter().filter(|x| *x.1 != 0).map(|(&a, &b)| (a, b)).collect();
                v.sort_unstable(); maxlen = maxlen.max(v.len());
                red[i] = Some(v);
            }
        }
    }
    eprintln!("back-substitution done, max reduced length {} ({:.1}s)", maxlen, t0.elapsed().as_secs_f64());
    let so = io::stdout(); let mut o = so.lock();
    for (ti, t) in targets.iter().enumerate() {
        match id.get(&pack(t)) {
            None => { writeln!(o, "T {} 0", ti).unwrap(); }
            Some(&i) => {
                let r = red[i as usize].as_ref().unwrap();
                writeln!(o, "T {} {}", ti, r.len()).unwrap();
                for &(m, c) in r { let e = unpack(ints[m as usize], n); writeln!(o, "{} {}", e.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "), c).unwrap(); }
            }
        }
    }
    eprintln!("total {:.1}s", t0.elapsed().as_secs_f64());
}
