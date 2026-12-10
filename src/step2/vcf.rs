// SPDX-License-Identifier: GPL-3.0-or-later
//! VCF and SAV input of step 2 (to be written).
use super::source::Source;
use super::Opts;

pub fn open(_o: &Opts, _model_ids: &[String]) -> Result<Box<dyn Source>, String> {
    Err("VCF and SAV input is not ported yet".to_string())
}
