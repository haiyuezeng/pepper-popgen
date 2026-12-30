#!/bin/bash

# ==============================================================================
# find_rbh_auto.sh - (全自动版) 寻找两个蛋白组间的相互最佳BLAST命中(RBH)对
#
# 功能:
#   1. 自动检查并创建BLAST数据库。
#   2. 执行两次反向的blastp。
#   3. 使用awk高效地找出相互最佳匹配的基因对。
#   4. 可选地根据蛋白序列相似度(percent identity)进行过滤。
#   5. 自动清理所有临时文件（包括BLAST数据库）。
#
# 使用方法:
#   bash find_rbh_auto.sh <proteome1.fasta> <proteome2.fasta> [min_identity]
#
# 参数:
#   proteome1.fasta: 第一个物种的蛋白FASTA文件。
#   proteome2.fasta: 第二个物种的蛋白FASTA文件。
#   min_identity: (可选) 要求的最低蛋白相似度(0-100)。默认为 80。
#
# 示例:
#   bash find_rbh_auto.sh variety1.fasta variety2.fasta 95
# ==============================================================================

# --- 1. 参数检查和变量设置 ---

# 检查输入参数数量
if [ "$#" -lt 2 ]; then
    echo "错误: 参数不足！"
    echo "使用方法: bash $0 <proteome1.fasta> <proteome2.fasta> [min_identity]"
    exit 1
fi

# 定义输入文件
PROTEOME1="$1"
PROTEOME2="$2"
MIN_IDENTITY=${3:-80}

# 从文件名中提取前缀
PREFIX1=$(basename "$PROTEOME1" .fasta)
PREFIX2=$(basename "$PROTEOME2" .fasta)
DB1="db_${PREFIX1}"
DB2="db_${PREFIX2}"

# 定义中间文件和最终输出文件
BLAST1_VS_2="${PREFIX1}_vs_${PREFIX2}.tsv"
BLAST2_VS_1="${PREFIX2}_vs_${PREFIX1}.tsv"
FINAL_OUTPUT="rbh_${PREFIX1}_${PREFIX2}_identity${MIN_IDENTITY}.tsv"

echo "--- 开始全自动RBH分析 ---"
echo "物种1: $PROTEOME1"
echo "物种2: $PROTEOME2"
echo "最低相似度阈值: ${MIN_IDENTITY}%"
echo "--------------------------"

# --- 2. 检查并创建BLAST数据库 ---

echo "步骤 1/4: 检查并创建BLAST数据库..."
# 为物种1创建数据库
if [ ! -f "${DB1}.pin" ]; then
    echo "  > 数据库 ${DB1} 不存在，正在创建..."
    makeblastdb -in "$PROTEOME1" -dbtype prot -out "$DB1"
else
    echo "  > 数据库 ${DB1} 已存在，跳过创建。"
fi

# 为物种2创建数据库
if [ ! -f "${DB2}.pin" ]; then
    echo "  > 数据库 ${DB2} 不存在，正在创建..."
    makeblastdb -in "$PROTEOME2" -dbtype prot -out "$DB2"
else
    echo "  > 数据库 ${DB2} 已存在，跳过创建。"
fi

# --- 3. 执行双向BLAST ---

echo "步骤 2/4: 运行 BLASTP ($PREFIX1 vs $PREFIX2)..."
blastp -query "$PROTEOME1" -db "$DB2" -out "$BLAST1_VS_2" \
    -evalue 1e-10 \
    -outfmt "6 qseqid sseqid pident" \
    -max_target_seqs 1

echo "步骤 3/4: 运行 BLASTP ($PREFIX2 vs $PREFIX1)..."
blastp -query "$PROTEOME2" -db "$DB1" -out "$BLAST2_VS_1" \
    -evalue 1e-10 \
    -outfmt "6 qseqid sseqid pident" \
    -max_target_seqs 1

# --- 4. 使用 AWK 寻找RBH并过滤 ---

echo "步骤 4/4: 寻找相互最佳匹配并按相似度 > ${MIN_IDENTITY}% 过滤..."
awk -v min_id="$MIN_IDENTITY" 'BEGIN{FS=OFS="\t"} FNR==NR{fwd[$1]=$2; ident[$1]=$3; next} fwd[$2]==$1 && ident[$2]>=min_id{print $2,$1}' "$BLAST1_VS_2" "$BLAST2_VS_1" > "$FINAL_OUTPUT"


# --- 5. 清理并报告结果 ---

echo "分析完成，正在清理临时文件..."
# 删除中间的blast结果文件和数据库文件
rm "$BLAST1_VS_2" "$BLAST2_VS_1"
rm ${DB1}.* ${DB2}.*

echo "--- 分析总结 ---"
echo "一对一的直系同源基因列表已保存到: $FINAL_OUTPUT"
echo "总共找到 $(wc -l < "$FINAL_OUTPUT") 对基因。"
echo "----------------"
