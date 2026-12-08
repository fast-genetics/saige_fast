// SPDX-License-Identifier: GPL-3.0-or-later
//! The answer key: what SAIGE 1.5.1 itself wrote for every case of tests/key/cases.tsv
//! (tests/key/make_key.sh). `saige_fast createSparseGRM --exact` must write the same bytes,
//! and must stop where SAIGE stopped.
use std::path::{Path, PathBuf};
use std::process::Command;

fn key() -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/key") }

fn prefix_of(set: &str) -> PathBuf {
    if set == "example" { key().join("saige_example/example") } else { key().join("sets").join(set) }
}

#[test]
fn every_case_of_the_key() {
    let cases = std::fs::read_to_string(key().join("cases.tsv")).unwrap();
    let tmp = std::env::temp_dir().join(format!("saige_fast_key_{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let (mut n, mut identical, mut stopped) = (0, 0, 0);
    let mut wrong = Vec::new();
    for line in cases.lines() {
        if line.starts_with('#') || line.trim().is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        let (name, set, threads, opts) = (f[0], f[1], f[2], f[3]);
        let dir = key().join("cases").join(name);
        let status: i32 = std::fs::read_to_string(dir.join("status")).unwrap_or_else(|_| panic!("no key for {name}")).trim().parse().unwrap();
        // the threads of the key and two other numbers: the result may not depend on them
        // and once without vector instructions (the path of other processors)
        for t in [threads, "1", "5", "plain"] {
            n += 1;
            let plain = t == "plain";
            let t = if plain { "3" } else { t };
            let out = tmp.join(format!("{name}_{t}{}", if plain { "p" } else { "" }));
            let run = Command::new(env!("CARGO_BIN_EXE_saige_fast"))
                .arg("createSparseGRM").arg(format!("--plinkFile={}", prefix_of(set).display()))
                .arg(format!("--outputPrefix={}", out.display())).arg(format!("--nThreads={t}")).arg("--exact")
                .args(opts.split_whitespace()).envs(plain.then_some(("SAIGE_FAST_PLAIN", "1"))).output().unwrap();
            let err = String::from_utf8_lossy(&run.stderr).to_string();
            if status != 0 {
                let want = std::fs::read_to_string(dir.join("error.txt")).unwrap_or_default();
                // SAIGE's own message, without R's "Error in ... :" line
                let msg: Vec<&str> = want.lines().filter(|l| !l.starts_with("Error") && !l.trim().is_empty()).map(|l| l.trim()).collect();
                if run.status.success() { wrong.push(format!("{name} ({t} threads): SAIGE stops, saige_fast does not")); }
                else if !msg.iter().all(|m| err.contains(m)) { wrong.push(format!("{name}: the message differs:\n{err}\nSAIGE:\n{want}")); }
                else { stopped += 1; }
                continue;
            }
            if !run.status.success() { wrong.push(format!("{name} ({t} threads): saige_fast stops: {err}")); continue; }
            let tail = std::fs::read_to_string(dir.join("name")).unwrap();
            let file = PathBuf::from(format!("{}{}", out.display(), tail.trim()));
            let got = std::fs::read(&file).unwrap_or_else(|_| panic!("{name}: {} was not written", file.display()));
            let ids = std::fs::read(format!("{}.sampleIDs.txt", file.display())).unwrap_or_default();
            if got != std::fs::read(dir.join("expected.mtx")).unwrap() { wrong.push(format!("{name} ({t} threads): the matrix differs")); }
            else if ids != std::fs::read(dir.join("expected.ids")).unwrap() { wrong.push(format!("{name} ({t} threads): the sample IDs differ")); }
            else { identical += 1; }
        }
    }
    let _ = std::fs::remove_dir_all(&tmp);
    println!("{n} runs: {identical} identical to SAIGE, {stopped} stopped as SAIGE stops, {} wrong", wrong.len());
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(n > 0);
}

/// The default mode differs from the exact mode by one thing: the pair SAIGE's loop never
/// reaches is in the matrix when it is related. Every case of the key: the same file, or the
/// same file with that one pair added.
#[test]
fn default_mode_adds_only_the_missed_pair() {
    let cases = std::fs::read_to_string(key().join("cases.tsv")).unwrap();
    let tmp = std::env::temp_dir().join(format!("saige_fast_default_{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let (mut same, mut added) = (0, 0);
    for line in cases.lines() {
        if line.starts_with('#') || line.trim().is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        let (name, set, threads, opts) = (f[0], f[1], f[2], f[3]);
        let dir = key().join("cases").join(name);
        if std::fs::read_to_string(dir.join("status")).unwrap().trim() != "0" { continue; }
        let out = tmp.join(name);
        let run = Command::new(env!("CARGO_BIN_EXE_saige_fast"))
            .arg("createSparseGRM").arg(format!("--plinkFile={}", prefix_of(set).display()))
            .arg(format!("--outputPrefix={}", out.display())).arg(format!("--nThreads={threads}"))
            .args(opts.split_whitespace()).output().unwrap();
        assert!(run.status.success(), "{name}: {}", String::from_utf8_lossy(&run.stderr));
        let tail = std::fs::read_to_string(dir.join("name")).unwrap();
        let got = std::fs::read_to_string(format!("{}{}", out.display(), tail.trim())).unwrap();
        let want = std::fs::read_to_string(dir.join("expected.mtx")).unwrap();
        if got == want { same += 1; continue; }
        let n: usize = want.lines().nth(1).unwrap().split(' ').next().unwrap().parse().unwrap();
        let (i, j) = saige_fast::sparse::missed_pair(n).unwrap();
        let exact: std::collections::HashSet<&str> = want.lines().skip(2).collect();
        let extra: Vec<&str> = got.lines().skip(2).filter(|l| !exact.contains(l)).collect();
        assert_eq!(extra.len(), 1, "{name}: more than one line differs");
        assert!(extra[0].starts_with(&format!("{} {}", j + 1, i + 1)), "{name}: the added pair is not the missed one: {}", extra[0]);
        assert_eq!(got.lines().count(), want.lines().count() + 1, "{name}");
        assert!(String::from_utf8_lossy(&run.stderr).contains("never compares"), "{name}: no note about the pair");
        added += 1;
    }
    let _ = std::fs::remove_dir_all(&tmp);
    println!("default mode: {same} cases the same file as SAIGE, {added} with the missed pair added");
    assert!(added >= 5 && same >= 20);
}
