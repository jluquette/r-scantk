#!/bin/bash

conda-build -c conda-forge -c bioconda -c jluquette r-scantk

anaconda upload  /home/ljl11/miniconda3_for_building/conda-bld/linux-64/r-scantk-1.0-py38r41h3fd9d12_6.tar.bz2
