# saige_fast

The sparse genetic relationship matrix of [SAIGE](https://github.com/saigegit/SAIGE)
(`createSparseGRM.R`, SAIGE 1.5.1) from a PLINK fileset: the same file, byte for byte, in a
fraction of the time, and the same matrix in the formats GCTA fastGWA, GRAB, GMMAT and STAAR
read.

**In progress.** The port reproduces SAIGE on the bundled answer key (`cargo test --release`);
the validation on public data and the benchmarks are being run, and this page will be
replaced by the full one with the first release. How to use it: [AGENTS.md](AGENTS.md).
The work is tracked in [fast-genetics/skills, issue 63](https://github.com/fast-genetics/skills/issues/63).

Licence: GPL-3.0-or-later. SAIGE is by Wei Zhou and the SAIGE authors, GPL (>= 2); see
[THIRD_PARTY.md](THIRD_PARTY.md).
