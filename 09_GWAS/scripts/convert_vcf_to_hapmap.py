import gzip
import sys

# 检查参数数量
if len(sys.argv) != 3:
    sys.exit("用法: python script.py <vcf> <out>")

# 获取输入输出文件名
vcffile = sys.argv[1]
outfile = sys.argv[2]

# 根据扩展名选择文件打开方式
infile = gzip.open(vcffile, "rt") if vcffile.endswith("gz") else open(vcffile, "r")
outfile = gzip.open(outfile, "wt") if outfile.endswith("gz") else open(outfile, "w")

headerline = []
is_header_found = False  # 标记是否找到标题行

for line in infile:
    line = line.strip()
    if line.startswith("#CHROM"):
        is_header_found = True
        headerline = line.split("\t")
        outfile.write("rs\talleles\tchrom\tpos\tstrand\tassembly\tcenter\tprotLSID\tassayLSID\tpanel\tQCcode")
        for i in range(9, len(headerline)):
            outfile.write("\t" + headerline[i])
        outfile.write("\n")

    if not line.startswith("#") and is_header_found:
        splitline = line.split("\t")
        if len(splitline[3]) == 1 and len(splitline[4]) == 1:  # 仅处理SNP
            rs_id = f"{splitline[0]}:{splitline[1]}"
            alleles = f"{splitline[3]}/{splitline[4]}"
            outfile.write(f"{rs_id}\t{alleles}\t{splitline[0]}\t{splitline[1]}\t+\tNA\tNA\tNA\tNA\tNA\tNA")

            for i in range(9, len(headerline)):  # 写入样本基因型
                genotype = splitline[i].split(":")[0]
                if genotype in ["0/0", "0|0"]:
                    outfile.write("\t" + splitline[3]*2)
                elif genotype in ["0/1", "0|1"]:
                    outfile.write("\t" + splitline[3] + splitline[4])
                elif genotype in ["1/1", "1|1"]:
                    outfile.write("\t" + splitline[4]*2)
                elif genotype in ["./.", "."]:
                    outfile.write("\tNN")
                else:
                    sys.exit(f"错误：{splitline[0]}:{splitline[1]} 无效基因型 {splitline[i]}")
            outfile.write("\n")

infile.close()
outfile.close()
