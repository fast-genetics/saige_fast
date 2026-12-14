#!/bin/bash
# gunzip the expected files in place: unpack_expected.sh expected
find "$1" -name '*.gz' -exec gunzip {} +
