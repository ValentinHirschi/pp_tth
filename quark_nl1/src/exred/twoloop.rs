//! q36, own algebra: Feynman graphs -> traces -> one two-loop family -> own integration-by-parts reduction (exact, modular in d).
//! Family (s = q^2 = -1 here, p1^2 = p2^2 = 0): D1=k^2 D2=(k-q)^2 D3=(k-p1)^2 D4=l^2 D5=(l-q)^2 D6=(k-l)^2 D7=(l-p1)^2.

pub type Ix = [i8; 7];
/// scaleless sectors by momentum routing (see `zero`)
pub fn zero(i: &Ix) -> bool {
    let has = |n: usize| i[n - 1] > 0; let ls = [4, 5, 7].iter().filter(|&&n| has(n)).count(); let ks = [1, 2, 3].iter().filter(|&&n| has(n)).count();
    if !has(6) { // product of two one-loop integrals: each needs D(q-channel) = both ends of q
        return !(has(1) && has(2)) || !(has(4) && has(5)); }
    if ls == 0 || ks == 0 { return true; }
    // with the 1/(k-l)^2 line: some route must carry momentum q: need a cut of the graph; vertices 0, q, p1 are joined through k and l
    // external points touched: D1,D4 -> 0 ; D2,D5 -> q ; D3,D7 -> p1. Non-zero only if points 0 and q are both touched.
    !((has(1) || has(4)) && (has(2) || has(5)))
}
