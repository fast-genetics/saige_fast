// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 2 input checks on the synthetic 240-sample answer key. Expected rows come
//! from the corresponding full scans and BURDEN tests of SAIGE 1.5.3.
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const KEY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/key/step12");
const COND: &str = "--condition=rs1_3,rs1_46";

struct Cases(PathBuf);

impl Cases {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("saige_fast_inputs_{}_{name}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn input(&self, option: &str, file: &str, contents: impl AsRef<[u8]>) -> String {
        let path = self.0.join(file);
        fs::write(&path, contents).unwrap();
        format!("--{option}={}", path.display())
    }

    /// A refusal must precede opening the result file. Each pass has a fresh output path.
    fn check(&self, args: &[&str], expected: Result<&str, &str>) {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        for exact in [false, true] {
            let out = self.0.join(format!("out{}", NEXT.fetch_add(1, Ordering::Relaxed)));
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_saige_fast"));
            cmd.current_dir(KEY).args(["SPAtests", "--GMMATmodelFile=s1/sq_default.rda",
                "--varianceRatioFile=s1/sq_default.varianceRatio.txt", "--SAIGEOutputFile"]).arg(&out).args(args);
            if exact { cmd.arg("--exact"); }
            let run = cmd.output().unwrap();
            let err = String::from_utf8_lossy(&run.stderr);
            match expected {
                Ok(want) => {
                    assert!(run.status.success(), "{cmd:?}: {err}");
                    assert_eq!(fs::read_to_string(&out).unwrap(), want, "{cmd:?}");
                }
                Err(message) => {
                    assert_eq!(run.status.code(), Some(1), "{cmd:?}: {err}");
                    assert!(err.contains(message), "{cmd:?}: {err}");
                    assert!(!out.exists(), "{cmd:?}");
                }
            }
        }
    }
}

impl Drop for Cases {
    fn drop(&mut self) { let _ = fs::remove_dir_all(&self.0); }
}

fn selected(file: &str, keep: impl Fn(&str) -> bool) -> String {
    let text = fs::read_to_string(format!("{KEY}/{file}.txt")).unwrap();
    let mut rows = text.split_inclusive('\n');
    let header = rows.next().unwrap();
    let result = rows.filter(|l| keep(l)).collect::<String>();
    assert!(!result.is_empty());
    format!("{header}{result}")
}

#[test]
fn bed_header_is_checked_before_single_region_and_conditioning_reads() {
    let cases = Cases::new("header");
    let mut bed = fs::read(format!("{KEY}/small.bed")).unwrap();
    // Both dimensions are multiples of four. Sample-major and SNP-major have the same size.
    for (header, error) in [([0x6c, 0x1b, 0], "SNP-major"), ([0x6c, 0x1b, 2], "SNP-major"),
                            ([0, 0x1b, 1], "BED header"), ([0x6c, 0, 1], "BED header")] {
        bed[..3].copy_from_slice(&header);
        let input = cases.input("bedFile", "bad.bed", &bed);
        for group in [false, true] {
            let mut args = vec![&input[..], "--bimFile=small.bim", "--famFile=small.fam", "--chrom=1"];
            if group { args.push("--groupFile=s2g/groups/small.txt"); }
            cases.check(&args, Err(error));
            args.push(COND);
            cases.check(&args, Err(error));
        }
    }
}

#[test]
fn plink_keeps_quoted_ids_with_and_without_ranges() {
    let cases = Cases::new("plink");
    // GENE1, plus the second conditioning marker. Add one unselected marker to
    // the group so ignoring the list would also change the BURDEN results.
    let group = fs::read_to_string(format!("{KEY}/s2g/groups/small.txt")).unwrap();
    let mut lines = group.lines();
    let group = cases.input("groupFile", "group", format!("{} rs1_44\n{} lof\n", lines.next().unwrap(), lines.next().unwrap()));
    let ids: Vec<String> = (1..=32).chain([46]).map(|i| format!("rs1_{i}")).collect();
    let list = cases.input("idstoIncludeFile", "ids", format!("rs1_1\r\n\"{}\"\r\n", ids[1..].join("\"\r\n\"")));
    let ranges = cases.input("rangestoIncludeFile", "ranges", "1\t90000\t100000\n");
    for (condition, single, burden) in [(false, "s2/sq_default", "s2g/gs_q_burden"), (true, "s2c/sc_q2", "s2gc/gc_q_burden")] {
        let want_single = selected(single, |l| ids.iter().any(|id| id == l.split('\t').nth(2).unwrap()));
        let want_burden = selected(burden, |l| l.starts_with("GENE1\t"));
        let mut args = vec!["--bedFile=small.bed", "--pgenPrefix=unused", &list];
        if condition { args.push(COND); }
        for with_ranges in [false, true] {
            if with_ranges { args.push(&ranges); }
            let mut scan = args.clone();
            scan.push("--chrom=1");
            cases.check(&scan, Ok(&want_single));
            let mut set = args.clone();
            set.extend(["--LOCO=FALSE", "--r.corr=1", &group, "--maxMAF_in_groupTest=0.05,0.5", "--is_single_in_groupTest=TRUE"]);
            cases.check(&set, Ok(&want_burden));
        }
    }
    let two_cols = cases.input("idstoIncludeFile", "two", "\"rs1_1\"\t\"rs1_2\"\n");
    cases.check(&["--bedFile=small.bed", "--chrom=1", &two_cols], Err("only include one column"));
    let quoted = cases.input("idstoIncludeFile", "quoted", "rs1_1\n\"rs1_2\"\n\" rs1_3 \"\n\"rs1_4,rs1_5\"\n");
    let first_two = selected("s2/sq_default", |l| l.starts_with("1\t1000\t") || l.starts_with("1\t2000\t"));
    cases.check(&["--bedFile=small.bed", "--chrom=1", &quoted], Ok(&first_two));
    let invalid = cases.input("rangestoIncludeFile", "invalid", "1 1000\n");
    cases.check(&["--bedFile=small.bed", "--chrom=1", &list, &invalid], Err("only include three columns"));
    // Even when present in the fileset, an excluded ID cannot be used for conditioning.
    let mut missing = vec!["--bedFile=small.bed", "--chrom=1", "--condition=rs1_44", &list, &ranges];
    cases.check(&missing, Err("1 conditioning markers are not found"));
    missing.push(&group);
    cases.check(&missing, Err("1 conditioning markers are not found"));
}

#[test]
fn dosage_inputs_precede_bed_and_read_the_same_quoted_ids() {
    let cases = Cases::new("dosage");
    let ids = cases.input("idstoIncludeFile", "ids", "2:1000:G:A\n\"2:3000:G:A\"\n");
    let mut args = vec!["--bedFile=small.bed", "--chrom=2", "--is_imputed_data=TRUE", &ids, "--pgenPrefix=unused"];
    let keep = |l: &str| l.starts_with("2\t1000\t") || l.starts_with("2\t3000\t");
    args.push("--savFile=fmt/d.sav");
    cases.check(&args, Ok(&selected("s2f/sf_sav_ds_q", keep)));
    // A bad lower-priority input must not affect a valid higher-priority one.
    args.pop();
    args.extend(["--vcfFile=fmt/d.vcf.gz", "--savFile=unused"]);
    cases.check(&args, Ok(&selected("s2f/sf_vcf_ds_q", keep)));
    args.extend(["--bgenFile=fmt/d.bgen", "--bgenFileIndex=fmt/d.bgen.bgi", "--AlleleOrder=ref-first"]);
    cases.check(&args, Ok(&selected("s2f/sf_bgen_ds_q", keep)));
}
