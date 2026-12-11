// SPDX-License-Identifier: GPL-3.0-or-later
//! The variance ratios (`extractVarianceRatio()` of R/SAIGE_fitGLMM_fast.R): for markers drawn
//! at random from those set aside when the genotypes were read, the variance of the score
//! with the relationship matrix over the variance without it; the mean of the ratios is what
//! step 2 scales its tests with. The markers are drawn with R's `sample()` from the state the
//! fit left R's generator in.
use super::arma::{cal_cv, dvec, fvec, FMat};
use super::fit::Hook;
use super::geno1::Markers;
use super::prep::Named;
use super::solver::Sigma;
use fast_cholmod::matrix176::{Solver, SymCsc, Triplets};
use fast_r_openblas::glm::Family;
use fast_r_openblas::{matprod, solve_inverse, t, Matrix};
use fast_rlib::rng::Rng;
use fast_rstats::stats::summary::mean;
use fast_rstats::text::as_character;

pub struct VrOpts {
    pub num_markers: usize,
    pub ratio_cv_cutoff: f64,
    pub cate: bool,
    pub cate_min_mac: Vec<f64>,
    pub cate_max_mac: Vec<f64>,
    pub include_nonauto: bool,
}

/// `--useSparseGRMforVarRatio=TRUE`: the files of the sparse relationship matrix and the samples of the model.
pub struct SparseVr<'a> {
    pub mtx: &'a str,
    pub ids_file: &'a str,
    pub model_ids: &'a [String],
}

/// `getSparseSigma()`: the sparse matrix of the file cut to the samples of the model in their
/// order, times the second variance component, with `(1 / W) * tau[1]` added to the diagonal;
/// and the factorisation R's `solve(sparseSigma, g, sparse = TRUE)` makes of it (CHOLMOD,
/// through fast_core). The cut-off of the relatedness is not applied here, as in SAIGE.
fn sparse_solver(sv: &SparseVr, w: &[f64], tau: [f64; 2]) -> Result<Solver, String> {
    if !std::path::Path::new(sv.mtx).is_file() { return Err(format!("sparseGRMFile {} does not exist!", sv.mtx)); }
    // Matrix::readMM(), with its warnings for a file that ends early
    let mm = crate::rsparse::read_mm(sv.mtx)?;
    for msg in &mm.warnings { eprintln!("Warning: {msg}"); }
    if mm.pattern { return Err(format!("{}: a matrix of the kind 'pattern' is not read here", sv.mtx)); }
    let trip = Triplets { nrow: mm.nr, ncol: mm.nc, symmetric: mm.symmetric, i: mm.i, j: mm.j, x: mm.x };
    if !std::path::Path::new(sv.ids_file).is_file() { return Err(format!("ERROR! sparseSigmaSampleIDFile {} does not exsit\n", sv.ids_file)); }
    let ids = crate::rsparse::read_ids(sv.ids_file)?;
    // merge() and sparseGRMLarge[indexIDofGRM, indexIDofGRM]: an ID that is there twice gives
    // the matrix more rows than the model has samples
    let (index, _) = crate::rsparse::merge_rows(sv.model_ids, &ids);
    // diag(sparseSigma) + (1/W) * tauVecNew[1], with W of the samples of the model
    if index.len() > w.len() { return Err(format!("dims [product {}] do not match the length of object [{}]", w.len(), index.len())); }
    if index.len() < w.len() { return Err(format!("{} samples of the model are not in {}", w.len() - index.len(), sv.ids_file)); }
    let sub = SymCsc::from_mm(&trip).and_then(|m| m.subset(&index)).map_err(|e| format!("{}: {e}", sv.mtx))?;
    let mut sigma = sub;
    for v in sigma.x.iter_mut() { *v *= tau[1]; }
    let d = sigma.diag();
    let nd: Vec<f64> = (0..d.len()).map(|i| d[i] + (1.0 / w[i]) * tau[0]).collect();
    let sigma = sigma.with_diag(&nd);
    Solver::new(&sigma).map_err(|e| format!("the variance ratios with the sparse matrix: {e}. R takes another route for this matrix (a sparse LU factorisation, or the ordering of METIS), which is not ported"))
}

/// One line of the variance ratio file: the ratio, its kind and its category.
pub struct VrLine {
    pub value: String,
    pub kind: &'static str,
    pub category: usize,
}

/// `innerProduct(x, y)` of SAIGE: products added one after the other in double.
fn inner(x: &[f64], y: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for i in 0..x.len() { s += x[i] * y[i]; }
    s
}

/// The chromosome of a marker as `extractVarianceRatio()` reads it: the text without a
/// leading "chr" (in any case) as a number, or nothing.
fn chr_number(s: &str) -> Option<f64> {
    let t = if s.len() >= 3 && s[..3].eq_ignore_ascii_case("chr") { &s[3..] } else { s };
    let t = t.trim();
    if t.is_empty() { return None; }
    t.parse::<f64>().ok().filter(|v| !v.is_nan())
}

/// The variance ratios, as the lines of the file. `x` is the matrix of the score test (the
/// transformed covariates), `xv` and `xxvx_inv` its companions from `ScoreTest_NULL_Model`;
/// `chr` gives the chromosome of every marker of the fileset.
#[allow(clippy::too_many_arguments)]
pub fn variance_ratios(s: &mut dyn Sigma, sparse: Option<&SparseVr>, vr: &Markers, family: Family, binary: bool, y: &[f64], x: &Named, xv: &Matrix, xxvx_inv: &Matrix, eta: &[f64], mu: &[f64],
                       tau: [f64; 2], chr: &[String], rng: &mut Rng, o: &VrOpts, hook: &mut dyn Hook, log: &mut Vec<String>) -> Result<Vec<VrLine>, String> {
    let n = y.len();
    let p = x.m.ncol;
    // W of the fitted model
    let w: Vec<f64> = (0..n).map(|i| { let sw = family.mu_eta(eta[i]) / family.variance(mu[i]).sqrt(); sw * sw }).collect();
    let (wf, tf) = (fvec(&w), [tau[0] as f32, tau[1] as f32]);
    // getSigma_X
    let xf = FMat::from_f64(n, p, &x.m.data);
    let mut sigma_ix = Matrix::zeros(n, p);
    for j in 0..p {
        let col = s.solve(&wf, tf, xf.col(j));
        sigma_ix.data[j * n..(j + 1) * n].copy_from_slice(&dvec(&col));
    }
    hook.at("getSigma_X", &[("", &sigma_ix.data)]);
    let mut sparse_solver = match sparse { Some(sv) => Some(sparse_solver(sv, &w, tau)?), None => None };
    if vr.is_empty() { return Err("No markers were found for variance ratio estimation. Please make sure there are at least 200 markers in each MAC category\n".to_string()); }
    log.push(format!("length(MACvector_forVarRatio):  {} ", vr.len()));
    // the markers of each category, in the random order they are tried in
    let mac: Vec<f64> = vr.mac.iter().map(|&m| m as f64).collect();
    let mut lists: Vec<Vec<usize>> = Vec::new();
    let draw = |rng: &mut Rng, idx: Vec<usize>| -> Result<Vec<usize>, String> {
        let xs: Vec<f64> = idx.iter().map(|&i| (i + 1) as f64).collect();
        Ok(rng.sample(&xs, Some(xs.len()), false)?.iter().map(|&v| v as usize - 1).collect())
    };
    if !o.cate {
        log.push("Only one variance ratio will be estimated using randomly selected markers with MAC >= 20".to_string());
        lists.push(draw(rng, (0..vr.len()).collect())?);
    } else {
        log.push("Categorical variance ratios will be estimated.".to_string());
        let ncat = o.cate_min_mac.len();
        for i in 0..ncat - 1 {
            lists.push(draw(rng, (0..vr.len()).filter(|&k| mac[k] > o.cate_min_mac[i] && mac[k] <= o.cate_max_mac[i]).collect())?);
        }
        let last: Vec<usize> = if o.cate_max_mac.len() == ncat - 1 {
            (0..vr.len()).filter(|&k| mac[k] > o.cate_min_mac[ncat - 1]).collect()
        } else {
            (0..vr.len()).filter(|&k| mac[k] > o.cate_min_mac[ncat - 1] && mac[k] <= o.cate_max_mac[ncat - 1]).collect()
        };
        lists.push(draw(rng, last)?);
        for (k, l) in lists.iter().enumerate() {
            if l.len() < o.num_markers {
                return Err(if k + 1 < ncat {
                    format!("ERROR! number of genetic variants in {}< MAC <= {} is lower than {}\nPlease include more markers in this MAC category in the plink file\n", as_character(o.cate_min_mac[k]), as_character(o.cate_max_mac[k]), o.num_markers)
                } else {
                    format!("ERROR! number of genetic variants in {}< MAC  is lower than {}\nPlease include more markers in this MAC category in the plink file\n", as_character(o.cate_min_mac[k]), o.num_markers)
                });
            }
        }
    }
    // t(X) %*% Sigma_iX and its inverse are the same for every marker
    let xt = t(&x.m);
    let xtsix_inv = solve_inverse(&matprod(&xt, &sigma_ix)?)?;
    let mut counts = vec![0i32; n];
    let mut out = Vec::new();
    for (k, list) in lists.iter().enumerate() {
        let mut num_markers0 = o.num_markers;
        let (mut ratios, mut ratios_noxadj): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
        let mut ratios_sparse: Vec<f64> = Vec::new();
        let mut at = 0usize;                 // indexInMarkerList - 1
        let mut tested = 0usize;
        loop {
            while tested < num_markers0 {
                if at >= list.len() { return Err("the markers for the variance ratio ran out in a way SAIGE's loop does not handle (an index past the end of its list)".to_string()); }
                let i = list[at];
                vr.counts(i, n, &mut counts);
                hook.at("Get_OneSNP_Geno_forVarRatio", &[("", &counts.iter().map(|&c| c as f64).collect::<Vec<_>>())]);
                let cn = chr_number(&chr[vr.index[i] as usize]);
                let mut total: i64 = counts.iter().map(|&c| c as i64).sum();
                if total as f64 / (2.0 * n as f64) > 0.5 { for c in counts.iter_mut() { *c = 2 - *c; } total = counts.iter().map(|&c| c as i64).sum(); }
                let ac = total as f64;
                at += 1;
                let use_it = match cn { Some(c) => (1.0..=22.0).contains(&c) || o.include_nonauto, None => false };
                if use_it {
                    let g0 = Matrix::new(n, 1, counts.iter().map(|&c| c as f64).collect());
                    // G = G0 - XXVX_inv %*% (XV %*% G0)
                    let adj = matprod(xxvx_inv, &matprod(xv, &g0)?)?;
                    let g_big: Vec<f64> = (0..n).map(|r| g0.data[r] - adj.data[r]).collect();
                    let sq = ac.sqrt();
                    let g: Vec<f64> = g_big.iter().map(|&v| v / sq).collect();
                    let q = inner(&g, y);
                    hook.at("innerProduct", &[("", &[q])]);
                    let m0 = mean(&g0.data);
                    let g_noxadj: Vec<f64> = (0..n).map(|r| (g0.data[r] - m0) / sq).collect();
                    let sigma_ig = dvec(&s.solve(&wf, tf, &fvec(&g_big)));
                    hook.at("getSigma_G", &[("", &sigma_ig)]);
                    let gt = Matrix::new(1, n, g_big.clone());
                    let sig = Matrix::new(n, 1, sigma_ig);
                    let a = matprod(&gt, &sig)?;
                    let b = matprod(&matprod(&matprod(&matprod(&gt, &sigma_ix)?, &xtsix_inv)?, &xt)?, &sig)?;
                    let var1 = (a.data[0] - b.data[0]) / ac;
                    let m1 = inner(mu, &g);
                    // pcginvSigma = solve(sparseSigma, g, sparse = T); var2sparseGRM = (t(g) %*% pcginvSigma)[1, 1]
                    if let Some(solver) = sparse_solver.as_mut() { ratios_sparse.push(var1 / solver.quad(&g)); }
                    hook.at("innerProduct", &[("", &[m1])]);
                    let gg: Vec<f64> = g.iter().map(|&v| v * v).collect();
                    let gg_n: Vec<f64> = g_noxadj.iter().map(|&v| v * v).collect();
                    let (v2, v2n) = if binary {
                        let m2: Vec<f64> = mu.iter().map(|&m| m * (1.0 - m)).collect();
                        (inner(&m2, &gg), inner(&m2, &gg_n))
                    } else {
                        (inner(&g, &g), inner(&g_noxadj, &g_noxadj))
                    };
                    hook.at("innerProduct", &[("", &[v2])]);
                    hook.at("innerProduct", &[("", &[v2n])]);
                    ratios.push(var1 / v2);
                    ratios_noxadj.push(var1 / v2n);
                    tested += 1;
                } else {
                    // SAIGE steps over the next marker as well when it leaves one out
                    at += 1;
                }
                if at == list.len() { tested = num_markers0; }
            }
            let mut ratio_cv = cal_cv(&fvec(&ratios)) as f64;
            hook.at("calCV", &[("", &[ratio_cv])]);
            if ratio_cv > o.ratio_cv_cutoff {
                log.push(format!("CV for variance ratio estimate using  {}  markers is  {}  >  {}", num_markers0, as_character(ratio_cv), as_character(o.ratio_cv_cutoff)));
                num_markers0 += 10;
                log.push(format!("try  {}  markers", num_markers0));
            } else {
                log.push(format!("CV for variance ratio estimate using  {}  markers is  {}  <  {}", num_markers0, as_character(ratio_cv), as_character(o.ratio_cv_cutoff)));
            }
            if at == list.len() {
                ratio_cv = o.ratio_cv_cutoff;
                log.push(format!("no more markers are available in the MAC category  {} ", k + 1));
            }
            if !(ratio_cv > o.ratio_cv_cutoff) { break; }
        }
        if !ratios_sparse.is_empty() { out.push(VrLine { value: as_character(mean(&ratios_sparse)), kind: "sparse", category: k + 1 }); }
        out.push(VrLine { value: as_character(mean(&ratios)), kind: "null", category: k + 1 });
        out.push(VrLine { value: as_character(mean(&ratios_noxadj)), kind: "null_noXadj", category: k + 1 });
    }
    Ok(out)
}

/// The variance ratio file as `write.table(varRatioTable, quote = F, col.names = F, row.names = F)` writes it.
pub fn file_text(lines: &[VrLine]) -> String {
    lines.iter().map(|l| format!("{} {} {}\n", l.value, l.kind, l.category)).collect()
}
