#!/usr/bin/env bash
# A484: genome-wide donor x cell-type pseudobulks of Velmeshev 2023 (Census 1a38e762), legacy builder, census_env.
exec "$(conda info --base)/envs/census_env/bin/python" -u \
  /home/maxine/Documents/paychere/scCircadianCancer/legacy/desync/common/build_pseudobulk.py \
  1a38e762-2465-418f-b81c-6a4bce261c34 /mnt/max8tb/data/CoPhaser_data/cancer_circadian/atlas_wg/velmeshev2023 \
  --census-version 2025-11-08 --threads 4 --min-cells 10
