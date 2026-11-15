
#!/bin/bash

# ========== 配置部分 ==========
PARTICLE="Deuteron"
ENERGY_RANGE="10GeV_100GeV"
HADRON_LIST="FTFP"

RECO_DIR="/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/reco_Quench/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}"

TXT_DIR="/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/TXT"

mkdir -p "$TXT_DIR"

TXT_FILE_NAME="${TXT_DIR}/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}"

# ========== 清理旧文件 ==========
echo "Cleaning up old files..."
rm -f "${TXT_FILE_NAME}.txt"
rm -f "${TXT_FILE_NAME}_part"*.txt

# ========== 收集所有 ROOT 文件 ==========
echo "Searching for ROOT files under: $RECO_DIR"

find "$RECO_DIR" -type f -name "*.root" | sort -V > "${TXT_FILE_NAME}.txt"

echo "Total ROOT files: $(wc -l < "${TXT_FILE_NAME}.txt")"

# ========== 每个 ROOT 文件生成一个 TXT ==========
echo "Generating individual TXT files..."

count=0

while IFS= read -r root_file; do

    filename=$(basename "$root_file")

    # 提取最后五位编号
    number="${filename%.reco.root}"
    number="${number##*.}"
    number="${number#0}"

    # echo ${number}

    # 每个 ROOT 文件生成一个 TXT
    output_file="${TXT_FILE_NAME}_part${number}.txt"

    echo "$root_file" > "$output_file"

    ((count++))

done < "${TXT_FILE_NAME}.txt"

# ========== 显示结果 ==========
echo "=================================="
echo "Done!"
echo "Total ROOT files : $(wc -l < "${TXT_FILE_NAME}.txt")"
echo "Total TXT files  : $count"
echo "=================================="

# ls -lh "${TXT_FILE_NAME}_part"*.txt
