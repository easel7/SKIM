#!/bin/bash

#### ML-SETUP
source /cvmfs/dampe.cern.ch/centos7/etc/setup_conda_python2.7_tensorflow2.1.sh
source /cvmfs/dampe.cern.ch/centos7/opt/ml-bgo-saturation-0.2.2/setup.sh
# source /cvmfs/dampe.cern.ch/centos7/opt/pevspace-ml-tracking-0-2-2/setup.sh
dampe_init trunk

# export PYTHONPATH=${CONDA_PATH}/conda/lib/python2.7/site-packages:$PYTHONPATH

export SCRIPT_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton
export SKIM_DIR=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/skim/allDeuteron-v6r0p15_10GeV_100GeV_FTFP
export FILES_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/10GeV_100GeV_FTFP/TXT
export LOG_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/10GeV_100GeV_FTFP/LOG

python ${SCRIPT_DIR}/skim_MC_newBGO_ML_XIONG.py \
    -O ${SKIM_DIR} \
    -i ${FILES_DIR}/allDeuteron-v6r0p15_10GeV_100GeV_FTFP_part${1}.txt \
    -s allDeuteron-v6r0p15_10GeV_100GeV_FTFP_part${1}.root -mc \
    -pid Deuteron  \
    > ${LOG_DIR}/allDeuteron-v6r0p15_10GeV_100GeV_FTFP_part${1}.log 2>&1

