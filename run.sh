#!/bin/bash

#### ML-SETUP
source /cvmfs/dampe.cern.ch/centos7/etc/setup_conda_python2.7_tensorflow2.1.sh
source /cvmfs/dampe.cern.ch/centos7/opt/ml-bgo-saturation-0.2.1/setup.sh
dampe_init trunk

export PYTHONPATH=${CONDA_PATH}/conda/lib/python2.7/site-packages:$PYTHONPATH

SCRIPT_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton
SKIM_DIR=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/skim/allDeuteron-v6r0p15_1TeV_10TeV_FTFP
FILES_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/TXT
LOG_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/LOG

python /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton/skim_MC_newBGO_ML_XIONG.py \
    -O /storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/skim/allDeuteron-v6r0p15_1TeV_10TeV_FTFP \
    -i /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/TXT/allDeuteron-v6r0p15_1TeV_10TeV_FTFP_part001.txt \
    -s allDeuteron-v6r0p15_1TeV_10TeV_FTFP_part001.root -mc -pid Deuteron