#!/bin/sh
# ========== 配置 ==========
PARTICLE="Deuteron"
ENERGY_RANGE="10TeV_100TeV"
HADRON_LIST="FTFP"
FIRST_FILE_NUMBER=0441
LAST_FILE_NUMBER=0441
sub_file_path=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/SUB

for ID in $(seq -w ${FIRST_FILE_NUMBER} ${LAST_FILE_NUMBER}); 
do
  sub_file=$sub_file_path/skim_dampe_Deuteron_${ENERGY_RANGE}_part${ID}.sub
  echo ${sub_file}
  condor_submit -spool -name sn01-htc.cr.cnaf.infn.it ${sub_file}
  sleep 0.5s
done