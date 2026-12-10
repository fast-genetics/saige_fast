// SPDX-License-Identifier: GPL-3.0-or-later
//! BGEN input of step 2 (to be written).
use super::source::Source;
use super::Opts;

pub fn open(_o: &Opts, _model_ids: &[String]) -> Result<Box<dyn Source>, String> {
    Err("BGEN input is not ported yet".to_string())
}
