#!/bin/bash

#### ML-SETUP
source /cvmfs/dampe.cern.ch/centos7/etc/setup_conda_python2.7_tensorflow2.1.sh
source /cvmfs/dampe.cern.ch/centos7/opt/ml-bgo-saturation-0.3.0/setup.sh
# source /cvmfs/dampe.cern.ch/centos7/opt/pevspace-ml-tracking-0-2-2/setup.sh
dampe_init trunk

# export PYTHONPATH=${CONDA_PATH}/conda/lib/python2.7/site-packages:$PYTHONPATH

export SCRIPT_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton
export SKIM_DIR=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/skim/allDeuteron-v6r0p15_1TeV_10TeV_FTFP
export FILES_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/TXT
export LOG_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/LOG

python /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton/skim_MC_newBGO_ML_XIONG_EventShow.py \
    -O /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton \
    -i /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/1TeV_10TeV_FTFP/TXT/allDeuteron-v6r0p15_1TeV_10TeV_FTFP_part0001_BK.txt \
    -s allDeuteron-v6r0p15_1TeV_10TeV_FTFP_part0001_BK.root -mc -pid Deuteron