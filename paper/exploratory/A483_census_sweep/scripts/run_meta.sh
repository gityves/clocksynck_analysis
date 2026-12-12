#!/usr/bin/env bash
# Census sweep step 1 through paper/common/run.sh (census_env has cellxgene_census).
exec "$(conda info --base)/envs/census_env/bin/python" -u "$(dirname "$0")/census_meta.py" "$@"
