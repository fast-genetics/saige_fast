// SPDX-License-Identifier: GPL-3.0-or-later
//! The single-variant tests conditioned on markers (`--condition`): the lookup of the
//! conditioning markers (`extract_genoIndex_condition()` of R/Geno.R), their own tests
//! (`assign_conditionMarkers_factors()` of src/Main.cpp) and the conditional test of every
//! tested marker (the block `if(t_isCondition)` of `SAIGEClass::getMarkerPval()`), as SAIGE
//! 1.5.3 computes them.
use super::num::{boost_qnorm, chisq1_sf, fmt_e6, fmt_logp, gemv};
use super::{spa, BimLine, Ctx, Opts, Score, Variant, Work};
use fast_openblas::v0334 as ob;
use fast_rlib::nmath::{pchisq, qnorm};
use std::collections::HashMap;

/// More conditioning markers are not ported: `pinv()` takes another route in Armadillo above
/// 25 (the divide and conquer of `dgesdd`).
pub const MAX_MARKERS: usize = 25;

/// What SAIGE prints when it fails on a BGEN file with `--condition`: R's table of markers is
/// NULL for this format, and `merge()` of data.table stops on it.
pub const BGEN_FAILS: &str = "Error in merge.data.table(conditionDat, markerInfo, by.x = \"SNP\", by.y = \"ID\",  : \n  The following columns listed in `by.y` are missing from y: [ID]\n(SAIGE 1.5.3 cannot condition on the markers of a BGEN file: its table of markers is empty for this format; saige_fast stops as SAIGE does, before any marker is read and without a result file)";

/// The conditioning markers after their own tests: what `assignConditionFactors()` keeps for
/// the single-variant tests and for the set tests.
pub struct Cond {
    pub n: usize,
    pub q: usize,
    /// `P2Mat`: n x q by columns, each column `sqrt(ratio) * P2Vec` of its marker
    pub p2: Vec<f64>,
    /// `VarInvMat = pinv(P1Mat * P2Mat)`: q x q by columns
    pub var_inv: Vec<f64>,
    /// `TstatVec`: the score of each marker
    pub tstat: Vec<f64>,
    /// `VarMat = P1Mat * P2Mat`: q x q by columns (the set tests of a binary trait)
    pub var_mat: Vec<f64>,
    /// `MAFVec`: the frequency of each marker (0 for a marker not read)
    pub maf: Vec<f64>,
    /// `w0G2_cond_Vec`: the weight of each marker, `--weights_for_condition` or the beta
    /// density of its frequency (0 for a marker not read)
    pub w: Vec<f64>,
    /// `pVec`: the p-value of each marker as written ("NA" for a marker not read)
    pub pvals: Vec<String>,
    /// `qsum`: the sum of `gtilde' y` times the weight of each marker
    pub qsum: f64,
    /// `gsumtildeVec`: the weighted sum of the genotypes adjusted for the covariates (`getadjG()`)
    pub gsum: Vec<f64>,
}

/// The conditional test of one marker: the columns `BETA_c`, `SE_c`, `Tstat_c`, `var_c`,
/// `p.value_c` and `p.value.NA_c` (before the flip of the sign), whether the conditional
/// saddlepoint approximation was made with the marker's own values where SAIGE reads values it
/// never set (`corrected`), and whether it took the fast form (`fast_form`, for the validation).
/// `g` is `G1tilde_P_G2tilde`, `sqrt(ratio) * gtilde' * P2Mat`, which the set tests weight.
pub struct CondOut { pub beta: f64, pub se: f64, pub tstat: f64, pub var: f64, pub pval: String, pub pval_na: String, pub corrected: bool, pub fast_form: bool, pub g: Vec<f64> }

/// What the saddlepoint approximation of the unconditional test leaves for the conditional one:
/// `m1`, and where it took the fast form (most samples without the allele, no sparse matrix)
/// the carriers' adjusted genotypes and means, `NAmu` and `NAsigma`.
pub struct MainSpa { pub m1: f64, pub fast: Option<FastParts> }

pub struct FastParts { pub g_nb: Vec<f64>, pub mu_nb: Vec<f64>, pub na_mu: f64, pub na_sigma: f64 }

/// `unlist(strsplit(condition, ","))`.
pub fn tokens(condition: &str) -> Vec<String> { super::region::rsplit(condition, &[','], false) }

/// R's `as.numeric()` of a text (`R_strtod`, the whole text after the spaces around it), `None`
/// where R warns (and the script then stops): an empty text is NA; decimal numbers (an
/// exponent mark without digits counts as none), hexadecimal ones, Inf, infinity and NaN.
fn r_as_numeric(s: &str) -> Option<f64> {
    let t = s.trim_matches(|c: char| c == ' ' || ('\t'..='\r').contains(&c));
    if t.is_empty() { return Some(f64::NAN); }
    let (neg, body) = match t.as_bytes()[0] { b'-' => (true, &t[1..]), b'+' => (false, &t[1..]), _ => (false, t) };
    let lower = body.to_ascii_lowercase();
    let b = lower.as_bytes();
    let digits = |i: &mut usize, hex: bool| -> usize { let s0 = *i; while *i < b.len() && (if hex { b[*i].is_ascii_hexdigit() } else { b[*i].is_ascii_digit() }) { *i += 1; } *i - s0 };
    let v = if lower == "nan" { f64::NAN } else if lower == "inf" || lower == "infinity" { f64::INFINITY }
    else if let Some(h) = lower.strip_prefix("0x") {
        let mut i = 2;
        let n_int = digits(&mut i, true);
        let mut n_frac = 0;
        if i < b.len() && b[i] == b'.' { i += 1; n_frac = digits(&mut i, true); }
        if n_int + n_frac == 0 { return None; }
        if i < b.len() && b[i] == b'p' { i += 1; if i < b.len() && (b[i] == b'+' || b[i] == b'-') { i += 1; } digits(&mut i, false); }
        if i != b.len() { return None; }
        let mut v = 0.0f64;
        for c in h.bytes().take_while(|c| c.is_ascii_hexdigit()) { v = v * 16.0 + (c as char).to_digit(16).unwrap() as f64; }
        v
    } else {
        let mut i = 0;
        let n_int = digits(&mut i, false);
        let mut n_frac = 0;
        if i < b.len() && b[i] == b'.' { i += 1; n_frac = digits(&mut i, false); }
        if n_int + n_frac == 0 { return None; }
        let mant = &lower[..i];
        let mut exp = String::new();
        if i < b.len() && b[i] == b'e' {
            i += 1;
            let s0 = i;
            if i < b.len() && (b[i] == b'+' || b[i] == b'-') { i += 1; }
            if digits(&mut i, false) > 0 { exp = lower[s0..i].to_string(); }
        }
        if i != b.len() { return None; }
        let text = if exp.is_empty() { mant.to_string() } else { format!("{mant}e{exp}") };
        text.parse::<f64>().unwrap_or(0.0)
    };
    Some(if neg { -v } else { v })
}

/// `convertoNumeric(strsplit(weights_for_condition, ",")[[1]], "weights_for_condition")`.
pub fn parse_weights(text: &str) -> Result<Vec<f64>, String> {
    if text.is_empty() { return Ok(Vec::new()); }
    tokens(text).iter().map(|t| r_as_numeric(t).ok_or_else(|| "weights_for_condition is not numeric\n".to_string())).collect()
}

/// The merge of the conditioning markers with R's table of markers (`ID` against each name of
/// the list), the rows of each name in the order of the table's key (that of the file for one
/// ID); a name that is not found, or found more than once, stops the run.
pub fn lookup<'a>(ids: &[String], rows: impl Iterator<Item = (&'a str, u64)>) -> Result<Vec<u64>, String> {
    let wanted: std::collections::HashSet<&str> = ids.iter().map(|s| s.as_str()).collect();
    let mut by_id: HashMap<&str, Vec<u64>> = HashMap::new();
    for (id, gi) in rows { if wanted.contains(id) { by_id.entry(id).or_default().push(gi); } }
    let mut gis = Vec::with_capacity(ids.len());
    for id in ids { if let Some(v) = by_id.get(id.as_str()) { gis.extend_from_slice(v); } }
    if gis.len() != ids.len() {
        return Err(format!("{} conditioning markers are not found in the geno file. Please Check.\n", ids.len() as i64 - gis.len() as i64));
    }
    Ok(gis)
}

/// The conditioning markers of a PLINK fileset: R's table (`fread` of the marker file, the
/// markers of `--chrom`, those of `--idstoIncludeFile`, none with `--rangestoIncludeFile`).
pub(crate) fn lookup_plink(bim: &[BimLine], o: &Opts) -> Result<Vec<u64>, String> {
    if bim.iter().all(|b| !b.id.is_empty() && b.id.bytes().all(|c| c.is_ascii_digit() || c == b'.' || c == b'-')) {
        return Err("--condition with a PLINK fileset whose marker IDs are all numbers is not ported: R reads them as numbers, and the merge with the names of --condition is not the one of text".to_string());
    }
    let numeric = bim.iter().all(|b| !b.chr.is_empty() && b.chr.len() <= 9 && b.chr.bytes().all(|c| c.is_ascii_digit()));
    let want: Option<std::collections::HashSet<String>> = if o.ids_file.is_empty() { None } else {
        let text = std::fs::read_to_string(&o.ids_file).map_err(|e| format!("cannot read {}: {e}", o.ids_file))?;
        Some(text.lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty()).collect())
    };
    let ranges = !o.ranges_file.is_empty();
    let rows = bim.iter().enumerate().filter(|(_, b)| {
        if ranges { return false; }
        let chr = if numeric { b.chr.parse::<u64>().unwrap().to_string() } else { b.chr.clone() };
        if !o.chrom.is_empty() && chr != o.chrom { return false; }
        want.as_ref().is_none_or(|w| w.contains(&b.id))
    }).map(|(i, b)| (b.id.as_str(), i as u64));
    lookup(&o.condition, rows)
}

/// `as.character()` of R for the position of the fake second marker: 15 significant digits,
/// the scientific form where it is shorter.
fn r_as_character(x: f64) -> String {
    if x.is_nan() { return "NA".to_string(); }
    if x.is_infinite() { return if x > 0.0 { "Inf".to_string() } else { "-Inf".to_string() }; }
    if x.fract() == 0.0 && x.abs() < 1e15 {
        let fixed = format!("{}", x as i64);
        let digits = fixed.trim_start_matches('-');
        let e = digits.len() as i32 - 1;
        let mant = digits.trim_end_matches('0');
        let sci = format!("{}{}{}{}e{}{:02}", if x < 0.0 { "-" } else { "" }, &mant[..1], if mant.len() > 1 { "." } else { "" }, &mant[1..], if e < 0 { '-' } else { '+' }, e.abs());
        return if sci.len() < fixed.len() { sci } else { fixed };
    }
    format!("{x}")
}

/// The list of the VCF iterator: `condition` and the IDs; one ID gets a second one that is not
/// in any file (`chr:(pos + 2):N:N`), as SAIGE adds it.
pub fn vcf_list(ids: &[String]) -> Vec<String> {
    let mut list = ids.to_vec();
    if ids.len() == 1 {
        let parts: Vec<&str> = if ids[0].is_empty() { Vec::new() } else { ids[0].split(':').collect() };
        let chrom = parts.first().map(|s| s.to_string()).unwrap_or_else(|| "NA".to_string());
        let pos = parts.get(1).and_then(|p| r_as_numeric(p)).filter(|v| !v.is_nan()).map(|v| r_as_character(v + 2.0)).unwrap_or_else(|| "NA".to_string());
        list.push(format!("{chrom}:{pos}:N:N"));
    }
    list
}

/// The weights of `--weights_for_condition` against the number of conditioning markers.
pub fn check_weights(o: &Opts, q: usize) -> Result<(), String> {
    if let Some(w) = &o.weights_cond {
        if w.len() != q { return Err("The length of the provided weights for conditioning markers is not equal to the number of conditioning markers\n".to_string()); }
    }
    Ok(())
}

/// SAIGE's lines on standard output before the conditioning markers are looked up.
pub fn announce(fast_switched_off: bool) {
    if fast_switched_off { println!("is_fastTest is not working for conditional analysis."); }
    println!("Conducting conditional analysis. Please specify the conditioning markers in the order as they are store in the genotype/dosage file.");
}

/// A marker of a PLINK fileset as `PlinkClass::getOneMarker()` hands it over: the values of the
/// samples of the model (a missing genotype -1), the frequency and the missing rate.
pub fn plink_variant(raw: &[u8], pos_in_fam: &[usize], alt_first: bool) -> Variant {
    let n = pos_in_fam.len();
    let map: [f64; 4] = if alt_first { [2.0, -1.0, 1.0, 0.0] } else { [0.0, -1.0, 1.0, 2.0] };
    let mut counts = [0usize; 4];
    let mut g = Vec::with_capacity(n);
    let mut missing = Vec::new();
    for (i, &ind) in pos_in_fam.iter().enumerate() {
        let code = ((raw[ind / 4] >> (2 * (ind % 4))) & 3) as usize;
        counts[code] += 1;
        if code == 1 { missing.push(i); }
        g.push(map[code]);
    }
    let count = n - counts[1];
    let mut alt_freq = if count > 0 { (counts[2] + 2 * counts[0]) as f64 / count as f64 / 2.0 } else { 0.0 };
    if !alt_first { alt_freq = 1.0 - alt_freq; }
    Variant { chr: String::new(), pos: String::new(), id: String::new(), allele1: String::new(), allele2: String::new(),
              alt_freq, alt_counts: 0.0, missing_rate: counts[1] as f64 / n as f64, info: 1.0, g, missing }
}

/// `assign_conditionMarkers_factors()` for the single-variant tests: each conditioning marker,
/// as read (fewer than `q` where the VCF iterator ended; their rows stay zero), without any
/// filter: the variance ratio of its count before the imputation, `imputeGenoAndFlip()`, the
/// test with the covariates (and the sparse matrix where there is one), then the rows of `P1Mat`
/// and `P2Mat`, `VarMat = P1Mat * P2Mat` and its `pinv()`. `ctx` has no conditioning.
pub fn build(ctx: &Ctx, vars: Vec<Variant>, q: usize) -> Result<Cond, String> {
    let (m, o, n) = (ctx.m, ctx.o, ctx.m.n);
    // beta_dist(weights.beta), made before any marker is read
    let wb = &o.weights_beta;
    if wb.len() < 2 { return Err("--weights.beta with fewer than two values is not ported with --condition (SAIGE reads past the vector)".to_string()); }
    let beta = fast_boost::v190::native::BetaDistribution::new(wb[0], wb[1])?;
    let weights_zero = o.weights_cond.as_ref().is_none_or(|w| w.iter().all(|&x| x == 0.0));
    let sparse = ctx.sigma.is_some();
    let mut p1_rows: Vec<Vec<f64>> = vec![vec![0.0f64; n]; q];
    let mut p2_cols: Vec<Vec<f64>> = vec![vec![0.0f64; n]; q];
    let mut tstat = vec![0.0f64; q];
    let (mut maf_v, mut w_v, mut gy_v) = (vec![0.0f64; q], vec![0.0f64; q], vec![0.0f64; q]);
    let mut pvals = vec!["NA".to_string(); q];
    let mut gsum = vec![0.0f64; n];
    let mut work = Work::default();
    for (i, mut v) in vars.into_iter().enumerate().take(q) {
        let mut alt_freq = v.alt_freq;
        let maf0 = alt_freq.min(1.0 - alt_freq);
        let mac0 = maf0 * 2.0 * n as f64 * (1.0 - v.missing_rate);
        let ratio = ctx.var_ratio(mac0, sparse, false)?;
        let mut alt_counts = v.alt_counts;
        super::region::impute_flip(o, &mut v.g, &mut alt_freq, &mut alt_counts, &v.missing, mac0);
        let maf = alt_freq.min(1.0 - alt_freq);
        let mac = alt_counts.min((2 * n) as f64 - alt_counts);
        let g = &v.g;
        let (nonzero, g1) = super::region::carriers(g);
        let zero = || -> Vec<usize> { (0..n).filter(|&k| g[k] == 0.0).collect() };
        let pv = ctx.marker_pval(&g1, &nonzero, &zero, mac <= o.max_mac_er && m.binary, false, sparse, ratio, &mut work)
            .map_err(|e| if e.starts_with(super::er::ER_OVERFLOW) { format!("conditioning marker {}: {e}", v.id) } else { e })?;
        if let Some(k) = pv.er { super::er_note(&format!("conditioning marker {}", v.id), k); }
        // gtilde (the sparse test left it in work.adj) and P2Vec
        if !sparse {
            let (mut prod, mut gt) = (std::mem::take(&mut work.prod), std::mem::take(&mut work.adj));
            ctx.adj_g(&g1, &nonzero, &mut prod, &mut gt);
            (work.prod, work.adj) = (prod, gt);
        }
        let s = ratio.sqrt();
        let gt = &work.adj;
        for (k, x) in p1_rows[i].iter_mut().enumerate() { *x = s * gt[k]; }
        if sparse {
            for (x, &y) in p2_cols[i].iter_mut().zip(work.pcg.solution()) { *x = s * y; }
        } else {
            for (k, x) in p2_cols[i].iter_mut().enumerate() { *x = s * (gt[k] * m.mu2[k] * m.tau[0]); }
        }
        maf_v[i] = maf;
        if maf == 0.0 { eprintln!("ERROR: Conditioning marker is monomorphic"); }
        let w0 = match &o.weights_cond { Some(w) if !weights_zero => w[i], _ => beta.pdf(maf)? };
        w_v[i] = w0;
        // gy = gtilde' y, as the test of a marker of a region leaves it
        gy_v[i] = super::num::dot(gt, &m.y) * w0;
        for (s, &x) in gsum.iter_mut().zip(g.iter()) { *s += x * w0; }
        tstat[i] = pv.sc.tstat;
        pvals[i] = pv.text;
    }
    let var_mat = super::region::product(&p1_rows, &p2_cols, n, o.threads);
    drop(p1_rows);
    let var_inv = fast_openblas::v0334::arma156::pinv(q, &var_mat).map_err(|e| e.to_string())?;
    let mut p2 = Vec::with_capacity(n * q);
    for c in p2_cols { p2.extend_from_slice(&c); }
    let qsum = super::num::accu(&gy_v);
    super::region::adj_dense(m, &mut gsum);
    Ok(Cond { n, q, p2, var_inv, tstat, var_mat, maf: maf_v, w: w_v, pvals, qsum, gsum })
}

/// The conditional test of a marker: `gt` its genotypes adjusted for the covariates, `sc` its
/// unconditional test with the variance ratio `ratio`, `spa` what the saddlepoint approximation
/// of that test left (`None` where it did not run), `own` what it would have left for this marker.
///
/// A conditional statistic above `SPAcutoff^2` of a binary trait whose unconditional test ran
/// no saddlepoint approximation (the exact test, a statistic at most the cut-off, or NaN) makes
/// SAIGE 1.5.3 read `m1`, `p_iIndexComVecSize`, `NAmu`, `NAsigma`, `tol1` and the carriers'
/// vectors where they were never set for the marker (stack slots of `getMarkerPval`, left by
/// earlier calls). The correction takes what the approximation of the unconditional test would
/// have set for this marker (`own`): `m1 = mu' gtilde`, the share of non-carriers, and with the
/// fast form the carriers' `gtilde` and `mu`, `NAmu = m1 - gNB' muNB` and `NAsigma = var2 -
/// sum(muNB (1 - muNB) gNB^2)`; `tol1 = eps^0.25`. With `--exact` such a marker stops the run
/// (`Err(None)`).
pub(super) fn block(ctx: &Ctx, c: &Cond, sc: &Score, ratio: f64, gt: &[f64], spa: Option<&MainSpa>, own: &dyn Fn(&[f64]) -> MainSpa) -> Result<CondOut, Option<String>> {
    let (m, o) = (ctx.m, ctx.o);
    let (n, q) = (c.n, c.q);
    // sqrt(r) * gtilde' * P2Mat: dgemv('T') with alpha; then left to right, (G * V) * T and (G * V) * G'
    let mut g = vec![0.0f64; q];
    ob::dgemv(b'T', n, q, ratio.sqrt(), &c.p2, n, gt, 0.0, &mut g);
    let gv = gemv(true, q, q, &c.var_inv, &g);
    let t_temp = gemv(true, q, 1, &c.tstat, &gv)[0];
    let v_temp = gemv(false, 1, q, &g, &gv)[0];
    let s_c = sc.tstat - t_temp;
    let var_c = sc.var1 - v_temp;
    let mut stat_c = s_c * s_c / var_c;
    let mut pval_nospa;
    if var_c <= f64::MIN_POSITIVE {
        pval_nospa = 1.0;
        stat_c = 0.0;
    } else if !stat_c.is_nan() && stat_c.is_finite() {
        pval_nospa = chisq1_sf(stat_c);
    } else {
        pval_nospa = 1.0;
        stat_c = 0.0;
    }
    let (nospa_text, islog) = if pval_nospa != 0.0 {
        (fmt_e6(pval_nospa), false)
    } else {
        let logp = pchisq(stat_c, 1.0, false, true);
        pval_nospa = logp;
        (fmt_logp(logp), true)
    };
    let beta_c = s_c / var_c;
    let mut se_c = beta_c.abs() / stat_c.sqrt();
    let mut text = nospa_text.clone();
    let (mut corrected, mut fast_form) = (false, false);
    if m.binary && stat_c > fast_libm::pow(o.spa_cutoff, 2.0) {
        let owned;
        let st = match spa {
            Some(st) => st,
            None if o.exact => return Err(None),
            None => { corrected = true; owned = own(gt); &owned }
        };
        let m1 = st.m1;
        let q_c = s_c / (var_c / sc.var2).sqrt() + m1;
        let qinv_c = if (q_c - m1) > 0.0 { -1.0 * (q_c - m1).abs() + m1 } else if (q_c - m1) == 0.0 { m1 } else { (q_c - m1).abs() + m1 };
        fast_form = st.fast.is_some();
        let (p, mut conv) = if let Some(f) = &st.fast {
            let cgf = spa::Cgf { mu: &f.mu_nb, g: &f.g_nb, na_mu: f.na_mu, na_sigma: f.na_sigma, fast: true };
            spa::spa(&cgf, gt, q_c, qinv_c, pval_nospa, ctx.tol1, islog)
        } else {
            let cgf = spa::Cgf { mu: &m.mu, g: gt, na_mu: 0.0, na_sigma: 0.0, fast: false };
            spa::spa(&cgf, gt, q_c, qinv_c, pval_nospa, ctx.tol1, islog)
        };
        if conv {
            if !islog {
                // boost::math::quantile(normal, p / 2): an overflow error at 0 is caught
                let half = p / 2.0;
                if half.is_nan() || half > 0.5 { return Err(Some(format!("the conditional saddlepoint approximation gave the p-value {p}, outside what is ported"))); }
                if half > 0.0 { se_c = beta_c.abs() / boost_qnorm(half).abs(); } else { conv = false; }
            } else {
                let qv = qnorm(p / 2.0, 0.0, 1.0, false, true).abs();
                se_c = beta_c.abs() / qv;
            }
        }
        if !islog && p == 0.0 { conv = false; }
        if conv { text = if !islog { fmt_e6(p / 2.0) } else { fmt_logp(p) }; }
    }
    Ok(CondOut { beta: beta_c, se: se_c, tstat: s_c, var: var_c, pval: text, pval_na: nospa_text, corrected, fast_form, g })
}

/// For the validation of the correction (`--features cond_dump`, validation/step2/check_corrected_spa.R):
/// what the conditional saddlepoint approximation of a corrected marker starts from, into the
/// directory `$SAIGE_FAST_COND_DUMP`: the line `tstat_c var_c var2 carriers fast_form p.value_c`,
/// then `mu gtilde carrier` of every sample.
#[cfg(feature = "cond_dump")]
pub(super) fn dump(id: &str, gt: &[f64], mu: &[f64], c: &CondOut, var2: f64, nonzero: &[usize]) {
    use std::fmt::Write;
    let Ok(dir) = std::env::var("SAIGE_FAST_COND_DUMP") else { return };
    let mut carrier = vec![0u8; mu.len()];
    for &i in nonzero { carrier[i] = 1; }
    let mut s = format!("{:e} {:e} {:e} {} {} {}\n", c.tstat, c.var, var2, nonzero.len(), c.fast_form as u8, c.pval);
    for ((m, g), k) in mu.iter().zip(gt).zip(&carrier) { let _ = writeln!(s, "{m:e} {g:e} {k}"); }
    let _ = std::fs::write(format!("{dir}/{id}.txt"), s);
}
