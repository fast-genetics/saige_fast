// SPDX-License-Identifier: GPL-3.0-or-later
//! saige_fast: the sparse genetic relationship matrix of SAIGE from a PLINK fileset, the null
//! model of its step 1 (`step1`) and the single-variant tests of its step 2 (`step2`).
pub mod export;
pub mod geno;
pub mod refine;
pub mod rsparse;
pub mod sparse;
pub mod step1;
pub mod step2;
