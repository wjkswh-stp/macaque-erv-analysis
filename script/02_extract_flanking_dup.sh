#!/usr/bin/env bash
set -e
set -u
set -o pipefail

############################
# 用户需要检查/修改的参数
############################
GENOME="GCF_037993035.2_T2T-MFA8v1.1_genomic.fna"
CHR_SIZES="genome.chrom.sizes.txt"
ERV_BED="erv.bed"
OUTDIR="erv_dup_check"

FLANK=5000          # flank 长度：可改成 10000
PIDENT=95           # 比对一致性阈值
QCOV=80             # 覆盖度阈值
THREADS=8

mkdir -p "${OUTDIR}/tmp" "${OUTDIR}/logs"

echo "[1/6] 检查依赖软件..."
for cmd in bedtools awk sort makeblastdb blastn; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "ERROR: 找不到命令 $cmd，请先安装后再运行。"
        exit 1
    }
done

echo "[2/6] 提取 ERV 两侧 flanks..."
# 生成左右 flank BED
awk -v flank="$FLANK" '
NR==FNR {len[$1]=$2; next}
$1 !~ /^#/ && NF>=4 {
    chr=$1; s=$2; e=$3; id=$4;
    strand=($6=="" ? "." : $6);

    l1=s-flank; if (l1<0) l1=0;
    l2=s;
    r1=e;
    r2=e+flank;
    if (chr in len && r2>len[chr]) r2=len[chr];

    if (l2>l1) print chr"\t"l1"\t"l2"\t"id"_L\t0\t"strand;
    if (r2>r1) print chr"\t"r1"\t"r2"\t"id"_R\t0\t"strand;
}
' "$CHR_SIZES" "$ERV_BED" > "${OUTDIR}/tmp/erv_flanks.bed"

# 提取序列
bedtools getfasta \
  -fi "$GENOME" \
  -bed "${OUTDIR}/tmp/erv_flanks.bed" \
  -name \
  -fo "${OUTDIR}/tmp/erv_flanks.fa"

# 提取所有 ERV ID
awk 'NF>=4 {print $4}' "$ERV_BED" | sort -u > "${OUTDIR}/tmp/erv_ids.txt"

echo "[3/6] 建立 flank 序列数据库..."
makeblastdb \
  -in "${OUTDIR}/tmp/erv_flanks.fa" \
  -dbtype nucl \
  -out "${OUTDIR}/tmp/erv_flanks_db" \
  > "${OUTDIR}/logs/makeblastdb.log" 2>&1

echo "[4/6] 进行 flank vs flank 比对..."
blastn \
  -query "${OUTDIR}/tmp/erv_flanks.fa" \
  -db "${OUTDIR}/tmp/erv_flanks_db" \
  -task blastn \
  -dust no \
  -soft_masking false \
  -evalue 1e-20 \
  -max_target_seqs 50 \
  -max_hsps 1 \
  -num_threads "$THREADS" \
  -outfmt "6 qseqid sseqid pident length qlen bitscore" \
  > "${OUTDIR}/tmp/erv_flanks_vs_flanks.tsv"

echo "[5/6] 分类 ERV：unique / duplication-derived / ambiguous..."
awk -v pident="$PIDENT" -v qcov="$QCOV" '
function base(id) {
    sub(/::.*/, "", id);   # 去掉 bedtools getfasta 追加的坐标信息
    sub(/_[LR]$/, "", id); # 去掉 _L / _R
    return id
}
function side(id) {
    sub(/::.*/, "", id);
    if (id ~ /_L$/) return "L";
    if (id ~ /_R$/) return "R";
    return "?";
}

FNR==NR {
    all[$1]=1;
    next
}

$1 != $2 {
    qid=base($1);
    sid=side($1);
    tid=base($2);

    cov=($4 / $5) * 100.0;

    if ($3+0 >= pident && cov >= qcov && qid != tid) {
        key=qid SUBSEP sid;
        if (hit[key] == "") {
            hit[key] = tid;
        } else if (hit[key] !~ "(^|,)" tid "(,|$)") {
            hit[key] = hit[key] "," tid;
        }
    }
}

END {
    print "ERV_ID\tLeft_hit\tRight_hit\tClassification"
    for (id in all) {
        L = (hit[id SUBSEP "L"] == "" ? "." : hit[id SUBSEP "L"]);
        R = (hit[id SUBSEP "R"] == "" ? "." : hit[id SUBSEP "R"]);

        if (L=="." && R==".") {
            cls="unique_integration";
        } else if (L!="." && R!="." && L==R && L !~ /,/) {
            cls="duplication_derived";
        } else {
            cls="ambiguous";
        }

        print id "\t" L "\t" R "\t" cls
    }
}
' "${OUTDIR}/tmp/erv_ids.txt" "${OUTDIR}/tmp/erv_flanks_vs_flanks.tsv" \
| sort -k1,1 > "${OUTDIR}/erv_classification.tsv"

echo "[6/6] 生成汇总表和带注释的总表..."

# 汇总统计
awk 'NR>1 {c[$4]++} END {
    print "Class\tCount";
    print "unique_integration\t" (c["unique_integration"]+0);
    print "duplication_derived\t" (c["duplication_derived"]+0);
    print "ambiguous\t" (c["ambiguous"]+0);
}' "${OUTDIR}/erv_classification.tsv" > "${OUTDIR}/erv_classification_summary.tsv"

# 将分类结果回填到原始 ERV BED
awk '
NR==FNR && FNR>1 {
    cls[$1]=$4;
    lh[$1]=$2;
    rh[$1]=$3;
    next
}
NF>=4 {
    id=$4;
    print $0 "\t" (cls[id] ? cls[id] : "NA") "\t" (lh[id] ? lh[id] : ".") "\t" (rh[id] ? rh[id] : ".");
}
' "${OUTDIR}/erv_classification.tsv" "$ERV_BED" > "${OUTDIR}/erv_annotated.tsv"

echo "完成！输出文件："
echo "  - ${OUTDIR}/erv_flanks.bed"
echo "  - ${OUTDIR}/erv_flanks.fa"
echo "  - ${OUTDIR}/erv_classification.tsv"
echo "  - ${OUTDIR}/erv_classification_summary.tsv"
echo "  - ${OUTDIR}/erv_annotated.tsv"