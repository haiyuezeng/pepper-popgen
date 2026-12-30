#python get_longest_pep.py CM334_final.pep CM334_final_longest.pep
import sys

if len(sys.argv) != 3:
    print("Usage: python get_longest_pep.py <input.pep> <output_longest.pep>")
    sys.exit(1)

input_fasta = sys.argv[1]
output_fasta = sys.argv[2]

longest_transcripts = {} # 字典格式: gene_id -> (transcript_id, sequence)

current_id = ""
current_seq = []

def process_record(t_id, seq_list):
    if not t_id:
        return
    seq = "".join(seq_list)
    # 假设你的ID格式是 CM334T2T09g00010.1，以最后一个 "." 来切分出基因名
    gene_id = t_id.rsplit('.', 1)[0]
    
    if gene_id not in longest_transcripts:
        longest_transcripts[gene_id] = (t_id, seq)
    else:
        # 如果当前序列比字典里存的还要长，就替换掉它
        if len(seq) > len(longest_transcripts[gene_id][1]):
            longest_transcripts[gene_id] = (t_id, seq)

# 读取 FASTA 文件
with open(input_fasta, 'r') as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            process_record(current_id, current_seq)
            current_id = line[1:].split()[0] # 提取 > 后面的 ID
            current_seq = []
        else:
            current_seq.append(line)
    process_record(current_id, current_seq) # 处理最后一条序列

# 将结果写入新的 FASTA 文件（每行60个字符折行格式）
with open(output_fasta, 'w') as f:
    for gene_id, (t_id, seq) in longest_transcripts.items():
        f.write(f">{t_id}\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

print(f"Extraction complete! Saved to {output_fasta}")
print(f"Total representative genes retained: {len(longest_transcripts)}")
