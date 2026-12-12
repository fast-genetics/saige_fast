// SPDX-License-Identifier: GPL-3.0-or-later
//! The exact test SAIGE applies to the rarest variants of a binary trait ("efficient
//! resampling", `SKATExactBin_Work` of src/ER_binary_func.cpp with the classes of
//! src/Binary_HyperGeo.cpp and src/Binary_ComputeExact.cpp): with k carriers, every way of
//! choosing which of them are cases is enumerated (2^k configurations), each weighted by its
//! probability under the null model, and the p-value is the weight of the configurations
//! whose statistic is at least the observed one, with half the weight of the ties.
//! Only the enumeration is ported (k up to 12); SAIGE turns to random resampling when the
//! configurations outnumber two million, which its default (MAC <= 4) never reaches.
use super::num::{lchoose, mean};
use fast_libm::{exp, log};

/// The largest number of carriers the enumeration is ported for (SAIGE counts the
/// configurations with factorials in `int`, which overflow from 13 on).
pub const MAX_CARRIERS: usize = 12;

/// `HyperGeo::Run` and `Get_lprob`: the probability of each number of cases among the carriers.
fn hypergeo(k: usize, ncase: i32, group: &[i32], weight: &[f64]) -> Vec<f64> {
    let ngroup = group.len();
    let lweight: Vec<f64> = weight.iter().map(|&w| log(w)).collect();
    let mut tbl: Vec<Vec<f64>> = Vec::with_capacity(ngroup);
    let mut m_ref = 0.0f64;
    for i in 0..ngroup {
        if i < ngroup - 1 {
            tbl.push((0..=group[i]).map(|j| lchoose(group[i] as f64, j as f64) + lweight[i] * j as f64).collect());
        } else {
            let mut t = Vec::with_capacity(k + 1);
            for j in 0..=k as i32 {
                let v = lchoose(group[i] as f64, (ncase - j) as f64) + lweight[i] * (ncase as f64 - j as f64);
                if v > m_ref { m_ref = v; }
                t.push(v);
            }
            tbl.push(t);
        }
    }
    let mut kprob = vec![0.0f64; k + 1];
    fn rec(lprob: f64, idx: usize, used: i32, ncase: i32, group: &[i32], tbl: &[Vec<f64>], m_ref: f64, kprob: &mut [f64]) {
        if idx == group.len() - 1 {
            kprob[used as usize] += exp((lprob + tbl[idx][used as usize]) - m_ref);
            return;
        }
        for i in 0..=group[idx] {
            if used + i <= ncase { rec(lprob + tbl[idx][i as usize], idx + 1, used + i, ncase, group, tbl, m_ref, kprob); }
        }
    }
    rec(0.0, 0, 0, ncase, group, &tbl, m_ref, &mut kprob);
    let mut sum1 = 0.0f64;
    for &v in &kprob { sum1 += v; }
    kprob.iter().map(|&v| v / sum1).collect()
}

fn fact(n: i32) -> i32 { if n <= 1 { 1 } else { n.wrapping_mul(fact(n - 1)) } }

/// `SKATExactBin_Work(Z, res, pi1, ncase, idx, idxCompVec, ...)` for one variant: `g` the
/// genotypes of the carriers, `res` the residuals, `mu` the fitted probabilities, `idx` the carriers and
/// `idx_comp` everyone else.
pub fn exact_pvalue(g: &[f64], res: &[f64], mu: &[f64], ncase: usize, idx: &[usize], idx_comp: &[usize]) -> Result<f64, String> {
    let n = res.len();
    let k = idx.len();
    // Armadillo's mean() of the probabilities of the carriers (a monomorphic conditioning marker)
    if k == 0 { return Err("mean(): object has no elements".to_string()); }
    if k > MAX_CARRIERS { return Err(format!("the exact test of a variant with {k} carriers is not ported (at most {MAX_CARRIERS}): lower --max_MAC_for_ER")); }
    let p1: Vec<f64> = idx.iter().map(|&i| mu[i]).collect();
    let p2: Vec<f64> = idx_comp.iter().map(|&i| mu[i]).collect();
    // SKATExactBin_ComputeProb_Group: the carriers in ten groups by their probability
    let p1c: Vec<f64> = p1.iter().map(|&p| if p >= 1.0 { 0.999 } else { p }).collect();
    let (mut weight, mut group): (Vec<f64>, Vec<i32>) = (Vec::new(), Vec::new());
    let ngroup1 = 10;
    for i in 0..ngroup1 {
        let a1 = i as f64 / ngroup1 as f64;
        let a2 = (i + 1) as f64 / ngroup1 as f64;
        let sel: Vec<f64> = p1c.iter().copied().filter(|&p| p >= a1 && if i + 1 < ngroup1 { p < a2 } else { p <= a2 }).collect();
        if !sel.is_empty() {
            let p1temp = mean(&sel);
            weight.push(p1temp / (1.0 - p1temp));
            group.push(sel.len() as i32);
        }
    }
    let p2temp = mean(&p2);
    let p2odd = p2temp / (1.0 - p2temp);
    weight.push(p2odd);
    for w in weight.iter_mut() { *w /= p2odd; }
    group.push((n - k) as i32);
    let prob = hypergeo(k, ncase as i32, &group, &weight);
    // every number of cases is enumerated: C(k, i) configurations
    let total_k: Vec<usize> = (0..=k as i32).map(|i| (fact(k as i32) / (fact(i) * fact(k as i32 - i))) as usize).collect();
    let total: usize = total_k.iter().sum();
    // Z0 = Z * (0 - p), Z1 = Z * (1 - p) for the carriers
    let z0: Vec<f64> = (0..k).map(|i| g[i] * -p1[i]).collect();
    let z1: Vec<f64> = (0..k).map(|i| g[i] * (1.0 - p1[i])).collect();
    let odds: Vec<f64> = p1.iter().map(|&p| p / (1.0 - p)).collect();
    // the carriers that are cases (positive residual)
    let observed: Vec<usize> = (0..k).filter(|&i| res[idx[i]] > 0.0).collect();
    let mut pprod = 1.0f64;
    for &o in &odds { pprod *= o; }
    let (mut ts_z0, mut ts_z1) = (0.0f64, 0.0f64);
    for i in 0..k { ts_z0 += z0[i]; ts_z1 += z1[i]; }
    let stat_of = |arr: &[usize]| -> f64 { let mut one = ts_z0; for &l in arr { one += z1[l] - z0[l]; } let mut s = 0.0; s += one * one; s };
    let stat_inv = |arr: &[usize]| -> f64 { let mut one = ts_z1; for &l in arr { one += z0[l] - z1[l]; } let mut s = 0.0; s += one * one; s };
    let q = stat_of(&observed);
    let mut fprob = Vec::with_capacity(total);
    let mut teststat = Vec::with_capacity(total);
    let mut denomi = vec![0.0f64; k + 1];
    // the combinations of `size` of the k carriers in lexicographic order
    fn combos(k: usize, size: usize, start: usize, cur: &mut Vec<usize>, f: &mut dyn FnMut(&[usize])) {
        if cur.len() == size { f(cur); return; }
        for i in start..k { cur.push(i); combos(k, size, i + 1, cur, f); cur.pop(); }
    }
    for i in 0..=k {
        let mut cur = Vec::new();
        if i <= k / 2 + 1 {
            combos(k, i, 0, &mut cur, &mut |arr| {
                teststat.push(stat_of(arr));
                let mut temp = 1.0f64;
                for &l in arr { temp *= odds[l]; }
                fprob.push(temp);
                denomi[i] += temp;
            });
        } else {
            combos(k, k - i, 0, &mut cur, &mut |arr| {
                teststat.push(stat_inv(arr));
                let mut temp = pprod;
                for &l in arr { temp /= odds[l]; }
                fprob.push(temp);
                denomi[i] += temp;
            });
        }
    }
    let mut at = 0;
    let mut total_prob_sum = 0.0f64;
    for i in 0..=k {
        for j in at..at + total_k[i] { fprob[j] = fprob[j] / denomi[i] * prob[i]; total_prob_sum += fprob[j]; }
        at += total_k[i];
    }
    for f in fprob.iter_mut() { *f /= total_prob_sum; }
    let epsilon = 1e-6;
    let (mut n_num, mut n_same) = (0.0f64, 0.0f64);
    for i in 0..total {
        let mut temp1 = q - teststat[i];
        if temp1.abs() <= epsilon { temp1 = 0.0; }
        if temp1 <= 0.0 {
            n_num += fprob[i];
            if temp1 == 0.0 { n_same += fprob[i]; }
        }
    }
    Ok(n_num - n_same / 2.0)
}
