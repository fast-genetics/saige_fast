#!/bin/bash
# Probe of the original's image: sav's options, RSQLite's SQLite version.
cd /app
/app/.pixi/envs/default/bin/sav --version 2>&1 | head -3
/app/.pixi/envs/default/bin/sav import --help 2>&1 | head -60
pixi run Rscript -e 'library(RSQLite); print(packageVersion("RSQLite")); con <- dbConnect(SQLite(), ":memory:"); print(dbGetQuery(con, "select sqlite_version() as v")); print(try(dbGetQuery(con, "select CONCAT(1, 2) as c")))' 2>&1 | tail -8
which step2_SPAtests.R; pixi run which step2_SPAtests.R
nproc
