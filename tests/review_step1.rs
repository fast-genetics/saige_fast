// SPDX-License-Identifier: GPL-3.0-or-later
//! Step 1 regressions from the independent review. Re-encode the bundled synthetic
//! phenotypes so the expected fits are still the files of SAIGE 1.5.3 in the key.
use fast_rstats::serialize::gunzip;
use saige_fast::step1::frame::{read_table, Col};
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

const KEY: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/key/step12");
const PHENO: &str = include_str!("key/step12/pheno.txt");

struct Case(PathBuf);

impl Case {
    fn new(text: &str) -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let name = format!("saige_fast_review_step1_{}_{}", std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed));
        let dir = std::env::temp_dir().join(name);
        fs::create_dir(&dir).unwrap();
        fs::write(dir.join("pheno"), text).unwrap();
        Self(dir)
    }

    fn fit(&self, options: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_saige_fast")).current_dir(&self.0)
            .arg("fitNULLGLMM").arg(format!("--plinkFile={KEY}/small"))
            .args(["--phenoFile=pheno", "--outputPrefix=out"]).args(options).output().unwrap()
    }

    fn check_fit(&self, options: &[&str], key: &str) {
        let output = self.fit(options);
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
        let expected = |suffix: &str| fs::read(format!("{KEY}/s1/{key}.{suffix}")).unwrap();
        let stream = gunzip(&fs::read(self.0.join("out.rda")).unwrap()).unwrap();
        assert!(stream == gunzip(&expected("rda")).unwrap(), "{key}: model stream differs");
        assert_eq!(fs::read(self.0.join("out.varianceRatio.txt")).unwrap(), expected("varianceRatio.txt"));
    }

    fn check_stop(&self, options: &[&str], message: &str) {
        let output = self.fit(options);
        let err = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(1), "{err}");
        assert!(err.contains(message), "expected {message}, got {err}");
        for file in ["out.rda", "out.varianceRatio.txt"] {
            assert_eq!(fs::metadata(self.0.join(file)).unwrap().len(), 0, "{file}");
        }
    }
}

impl Drop for Case {
    fn drop(&mut self) { let _ = fs::remove_dir_all(&self.0); }
}

#[test]
fn quoted_separators_do_not_move_the_response() {
    for sep in ["  ", "\t", ","] {
        let mut table = ["IID", "\"site, name\"", "x2", "y_binary"].join(sep);
        for line in PHENO.lines().skip(1) {
            let row: Vec<_> = line.split('\t').collect();
            table.push_str(&format!("\n{}{}\"North{}Wing\"{}{}{}{}", row[0], sep, sep, sep, row[2], sep, row[4]));
        }
        // The fractional response has no match. Validation must see only the retained people.
        table.push_str(&format!("\nabsent{sep}North{sep}0{sep}0.5\n"));
        Case::new(&table).check_fit(&["--phenoCol=y_binary", "--traitType=binary", "--LOCO=FALSE"], "sb_noloco_nocov");
    }
}

#[test]
fn a_blank_character_level_is_the_reference_level() {
    let mut table = String::from("IID\tx1\tx2\ty_binary\n");
    for line in PHENO.lines().skip(1) {
        let row: Vec<_> = line.split('\t').collect();
        let level = if row[2] == "0" { "" } else { "1" };
        table.push_str(&format!("{}\t{}\t{level}\t{}\n", row[0], row[1], row[4]));
    }
    // fread sees a character column. complete.cases then drops this row for its blank
    // numeric x1, leaving levels "" and "1" with the same x21 indicator as in sb_default.
    table.push_str("absent\t\tother\t0\n");
    Case::new(&table).check_fit(&["--phenoCol=y_binary", "--traitType=binary", "--covarColList=x1,x2", "--qCovarColList=x2"], "sb_default");
}

#[test]
fn fread_distinguishes_quoted_na_text_and_empty_numeric_values() {
    let case = Case::new("IID, group, y\r\na,\"North,\"\"West\"\"\",1\r\nb,\"NA\",0\r\nc,NA,\r\nd,\"\",\"\"\r\ne,\"North\nWing\",1\r\n");
    let table = read_table(case.0.join("pheno").to_str().unwrap(), &["group".into(), "y".into()], &[]).unwrap();
    let Col::Str(group) = table.col("group").unwrap() else { panic!("expected a text column") };
    let values: Vec<_> = group.iter().map(Option::as_deref).collect();
    assert_eq!(values, [Some("North,\"\"West\"\""), Some("NA"), None, Some(""), Some("North\nWing")]);
    let Col::Num { v, .. } = table.col("y").unwrap() else { panic!("expected a numeric column") };
    assert_eq!(v.len(), 5);
    assert_eq!((v[0], v[1], v[4]), (1.0, 0.0, 1.0));
    assert!(v[2].is_nan() && v[3].is_nan());
}

#[test]
fn a_malformed_row_cannot_shift_the_response() {
    let options = ["--phenoCol=y"];
    Case::new("IID site y\nf1_1 North Wing 0\n").check_stop(&options, "line 2 has 4 fields");
    Case::new("IID site y\nf1_1 \"North Wing 0\n").check_stop(&options, "unterminated quoted field");
}

#[test]
fn binary_outcomes_are_checked_after_selection_and_matching() {
    let options = ["--phenoCol=y", "--traitType=binary", "--LOCO=FALSE"];
    let invalid = "phenotype value needs to be 0 or 1";
    Case::new("IID y\nf1_1 1\nf1_2 1\n").check_stop(&options, invalid);
    Case::new("IID y\nf1_1 0\nf1_2 0\n").check_stop(&options, "missing value where TRUE/FALSE needed");
    Case::new("IID y\nf1_1 0\nf1_2 1\nf1_3 0.5\n").check_stop(&options, invalid);
    Case::new("IID y\nf1_1 1\nf1_2 1\nabsent 0\n").check_stop(&options, invalid);
    let sample = Case::new("IID y\nf1_1 1\nf1_2 1\nf1_3 0\n");
    fs::write(sample.0.join("ids"), "f1_1\nf1_2\n").unwrap();
    sample.check_stop(&["--phenoCol=y", "--SampleIDIncludeFile=ids"], invalid);
    Case::new("IID y x\nf1_1 1 4\nf1_2 1 6\nf1_3 0 NA\n").check_stop(&["--phenoCol=y", "--covarColList=x"], invalid);
}

#[test]
fn empty_genotype_merge_is_a_controlled_stop() {
    Case::new("IID y x1 x2\nabsent 2 3 1\n").check_stop(
        &["--phenoCol=y", "--traitType=quantitative", "--covarColList=x1,x2"], "0 (non-NA) cases");
}
