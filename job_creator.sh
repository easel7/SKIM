#!/bin/bash

# ========== 配置 ==========
PARTICLE="Deuteron"
ENERGY_RANGE="10GeV_100GeV"
HADRON_LIST="FTFP"
FIRST_FILE_NUMBER=00001
LAST_FILE_NUMBER=20000

# ========== 路径配置 ==========
BASE_DIR="/storage/gpfs_data/dampe/users/xiongzheng"
SUB_DIR="${BASE_DIR}/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/SUB"
OUT_DIR="${BASE_DIR}/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/OUT"
ERR_DIR="${BASE_DIR}/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/ERR"
LOG_DIR="${BASE_DIR}/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/LOG"
SCRIPT_DIR="${BASE_DIR}/SKIM/DEUTERON/SkimSkeleton"

EXEC_SCRIPT="${SCRIPT_DIR}/launch_py_scripts_${ENERGY_RANGE}_ML.sh"

# 创建目录（如不存在）
mkdir -p "$SUB_DIR" "$OUT_DIR" "$ERR_DIR" "$LOG_DIR"

# ========== 生成提交文件 ==========
for ID in $(seq -w ${FIRST_FILE_NUMBER} ${LAST_FILE_NUMBER}); 
do
  SUB_FILE="${SUB_DIR}/skim_dampe_${PARTICLE}_${ENERGY_RANGE}_part${ID}.sub"

  cat <<EOL > "${SUB_FILE}"
universe = vanilla
JobBatchName = skim${PARTICLE}_${ENERGY_RANGE}_p${ID}

executable = ${EXEC_SCRIPT}
arguments  = ${ID}

output = ${OUT_DIR}/outputFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.out
error  = ${ERR_DIR}/errorFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.err
log    = ${LOG_DIR}/logFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.log

ShouldTransferFiles = Yes
WhenToTransferOutput = ON_EXIT
RequestMemory = 4000

queue 1
EOL

done

echo "✅ 所有 .sub 文件生成完毕，存放于: $SUB_DIR"