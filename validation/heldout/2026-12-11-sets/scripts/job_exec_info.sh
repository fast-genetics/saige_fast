#!/bin/bash
# Which executable of the original was run (SAIGE image): hashes of the script and of the compiled library
cd /app
pixi run bash -c 'S=$(which step2_SPAtests.R); echo "script $S"; sha256sum "$S"; L=$(Rscript -e "cat(system.file(\"libs\",\"SAIGE.so\",package=\"SAIGE\"))"); echo "lib $L"; sha256sum "$L"; Rscript -e "cat(as.character(packageVersion(\"SAIGE\")),R.version.string,\"\\n\")"' 2>&1 | grep -v Warning | tee $VOLDIR/expected/executable.txt
