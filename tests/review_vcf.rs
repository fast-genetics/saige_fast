// SPDX-License-Identifier: GPL-3.0-or-later
//! Regression cases for the VCF reader and conditioning weights, checked with
//! SAIGE 1.5.3 on the simulated files of tests/key/step12.
use std::fs;
use std::process::Command;

const KEY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/key/step12");

fn scratch(name: &str) -> String {
    let dir = std::env::temp_dir().join(format!("saige_fast_{name}_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir.to_string_lossy().into_owned()
}

fn scan(model: &str, out: &str, exact: bool) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_saige_fast"));
    cmd.arg("SPAtests")
        .arg(format!("--GMMATmodelFile={KEY}/s1/{model}.rda"))
        .arg(format!("--varianceRatioFile={KEY}/s1/{model}.varianceRatio.txt"))
        .arg("--LOCO=FALSE")
        .arg(format!("--SAIGEOutputFile={out}"));
    if exact { cmd.arg("--exact"); }
    cmd
}

/// Cut the bundled VCF before and after FORMAT on the 27th record, then inside
/// the samples of the 71st (sc_vcf_cut30_c1 of validation/step2/make_small_cut.py).
/// SAIGE completes the index and diagnoses the incomplete record on stderr.
#[test]
fn a_short_vcf_reports_the_first_bad_record_once() {
    let dir = scratch("cut_vcf");
    let vcf = format!("{dir}/cut.vcf.gz");
    let data = fs::read(format!("{KEY}/fmt/d.vcf.gz")).unwrap();
    fs::copy(format!("{KEY}/fmt/d.vcf.gz.csi"), format!("{vcf}.csi")).unwrap();
    let key = format!("{KEY}/s2f/sf_vcf_ds_noloco.txt");
    let full = fs::read_to_string(&key).unwrap();
    for (cut, record, error) in [
        (11338, 27, "Error: FMT column empty"),
        (11344, 27, "Error: Truncated file. No indiv VCf data."),
        (data.len() * 3 / 10, 71, "Error: incorrect number of sample columns at position 1:71000"),
    ] {
        fs::write(&vcf, &data[..cut]).unwrap();
        let prefix: String = full.split_inclusive('\n').take(record).collect();
        for (exact, threads) in [(false, 1), (false, 3), (true, 1), (true, 3)] {
            let out = format!("{dir}/scan_{cut}_{exact}_{threads}");
            let run = scan("sb_noloco_nocov", &out, exact)
                .arg(format!("--vcfFile={vcf}"))
                .args(["--vcfField=DS", "--chrom=1"])
                .arg(format!("--nThreads={threads}"))
                .output().unwrap();
            let log = String::from_utf8(run.stderr).unwrap();
            assert!(run.status.success(), "{log}");
            let errors: Vec<_> = log.lines().filter(|l| l.starts_with("Error: ")).collect();
            assert_eq!(errors, [error]);
            assert_eq!(fs::read_to_string(&out).unwrap(), prefix);
            assert_eq!(fs::read(format!("{out}.index")).unwrap(), fs::read(format!("{key}.index")).unwrap());
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn conditioning_weights_follow_r_numeric_conversion() {
    use saige_fast::step2::cond::parse_weights;
    assert_eq!(parse_weights("0x0.8p0, 0X1.8P+1,-0xF.ap-1,0x1.8,0x1p-1").unwrap(),
               [0.5, 3.0, -7.8125, 1.5, 0.5]);
    for bad in ["0x1p", "0x1p-", "0x1p1x", "1e-"] {
        assert_eq!(parse_weights(bad).unwrap_err(), "weights_for_condition is not numeric\n");
    }
}

/// gc_q_weights of validation/step2/cases_small_sets_cond.txt. In exact mode
/// both spellings give all of SAIGE's files. In default mode compare to decimal
/// weights so that the documented set-test corrections are included on both sides.
#[test]
fn hexadecimal_weights_preserve_the_conditional_results() {
    let dir = scratch("hex_weights");
    for exact in [false, true] {
        let decimal = format!("{dir}/decimal_{exact}");
        let hex = format!("{dir}/hex_{exact}");
        for (out, weights) in [(&decimal, "2,0.5"), (&hex, "0x1p1,0x0.8p0")] {
            let run = scan("sq_default", out, exact)
                .arg(format!("--bedFile={KEY}/small.bed"))
                .arg(format!("--groupFile={KEY}/s2g/groups/small_w.txt"))
                .args(["--maxMAF_in_groupTest=0.01,0.5", "--condition=rs1_3,rs1_46"])
                .arg(format!("--weights_for_condition={weights}"))
                .output().unwrap();
            assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        }
        for suffix in ["", ".index", ".singleAssoc.txt"] {
            let got = fs::read(format!("{hex}{suffix}")).unwrap();
            assert!(got == fs::read(format!("{decimal}{suffix}")).unwrap(), "{hex}{suffix}");
            if exact {
                let key = format!("{KEY}/s2gc/gc_q_weights.txt{suffix}");
                assert!(got == fs::read(&key).unwrap(), "different from {key}");
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
