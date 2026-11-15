# ========== 配置部分 ==========
PARTICLE="Deuteron"
ENERGY_RANGE="10GeV_100GeV"
HADRON_LIST="FTFP"

# 主目录
RECO_DIR=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/reco_Quench/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}
TXT_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/TXT
mkdir -p "$TXT_DIR"  # 确保输出目录存在
TXT_FILE_NAME=${TXT_DIR}/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}_2

# ========== 清空旧输出 ==========
echo "🧹 Cleaning up old file list: ${TXT_FILE_NAME}.txt"
> "${TXT_FILE_NAME}.txt"

# # ========== 收集所有 .root 文件 ==========
echo "🔍 Searching for .root files under: $RECO_DIR"
find "$RECO_DIR" -type f -name "*.root" | sort -V >> "${TXT_FILE_NAME}.txt"
echo "📄 Total entries: $(wc -l < "${TXT_FILE_NAME}.txt")"

# ========== 拆分每 50 行 ==========
echo "📦 Splitting file into chunks of 50 lines..."
split -d -l 50 --numeric-suffixes=1 --suffix-length=5 --additional-suffix=.txt "${TXT_FILE_NAME}.txt" "${TXT_FILE_NAME}_part"

# ========== 显示拆分结果 ==========
part_count=$(ls "${TXT_FILE_NAME}_part"*.txt 2>/dev/null | wc -l)
echo "✅ Done. Total parts created: $part_count"
echo "📂 Parts: "
ls "${TXT_FILE_NAME}_part"*.txt