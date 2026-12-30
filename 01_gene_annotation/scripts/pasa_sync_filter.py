#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os
import re
import argparse

# --- 配置严格质控参数 ---
STOP_CODONS = {'TAA', 'TAG', 'TGA'}
VALID_AA = set("ACDEFGHIKLMNPQRSTVWYBZX*.")
VALID_DNA = set("ACGTNacgtn")

def read_fasta(filepath):
    """读取 FASTA 文件，返回 ID 和 序列 的字典"""
    seqs = {}
    with open(filepath, 'r') as f:
        header = None
        seq = []
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if header:
                    seqs[header] = "".join(seq)
                header = line[1:].split()[0]  # 只取第一列作为纯净ID
                seq = []
            else:
                seq.append(line)
        if header:
            seqs[header] = "".join(seq)
    return seqs

def check_cds(seq):
    """检测 CDS 序列错误 (严格模式)"""
    errors = []
    seq_upper = seq.upper()
    length = len(seq)
    
    if length % 3 != 0:
        errors.append(f"CDS Length ({length}) is not divisible by 3")

    invalid_chars = set(seq_upper) - VALID_DNA
    if invalid_chars:
        errors.append(f"CDS Contains invalid characters: {','.join(invalid_chars)}")

    if length >= 3 and seq_upper[:3] != "ATG":
        errors.append(f"CDS Does not start with ATG (Starts with {seq_upper[:3]})")

    internal_stops = []
    # range 到 length-3，允许最后一位是终止密码子
    for i in range(0, length - 3, 3):
        codon = seq_upper[i:i+3]
        if codon in STOP_CODONS:
            internal_stops.append(f"{codon}@pos{i+1}")
            if len(internal_stops) >= 3:
                internal_stops.append("...")
                break
    
    if internal_stops:
        errors.append(f"CDS Premature stop codon(s) found: {', '.join(internal_stops)}")

    return errors

def check_pep(seq):
    """检测 PEP 序列错误 (严格模式)"""
    errors = []
    seq_upper = seq.upper()
    length = len(seq)

    if length < 10:
        errors.append(f"PEP Sequence is too short ({length} aa)")

    if not seq_upper.startswith('M'):
        errors.append(f"PEP Does not start with Methionine (Starts with {seq_upper[:1] if length>0 else 'None'})")

    # 允许序列最后一位是终止符，只检查内部
    seq_body = seq_upper[:-1] if seq_upper.endswith(('*', '.')) else seq_upper
    if '*' in seq_body or '.' in seq_body:
        errors.append("PEP Contains internal stop characters ('*' or '.')")

    invalid_chars = set(seq_upper) - VALID_AA
    if invalid_chars:
        errors.append(f"PEP Contains invalid Amino Acid characters: {','.join(invalid_chars)}")

    return errors

def parse_gff3_relations(gff_file):
    """解析 GFF3，建立 mRNA 与 Gene 的父子映射关系"""
    transcript_to_gene = {}
    gene_to_transcripts = {}
    
    with open(gff_file, 'r') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split('\t')
            if len(parts) < 9: continue
            
            feat_type = parts[2]
            attrs = parts[8]
            
            id_match = re.search(r'ID=([^;\n]+)', attrs)
            parent_match = re.search(r'Parent=([^;\n]+)', attrs)
            
            feat_id = id_match.group(1) if id_match else None
            parent_id = parent_match.group(1) if parent_match else None
            
            # PASA 和 EVM 通常使用 mRNA 或 transcript 表示转录本
            if feat_type in ['mRNA', 'transcript'] and feat_id and parent_id:
                transcript_to_gene[feat_id] = parent_id
                if parent_id not in gene_to_transcripts:
                    gene_to_transcripts[parent_id] = set()
                gene_to_transcripts[parent_id].add(feat_id)
                
    return transcript_to_gene, gene_to_transcripts

def main():
    parser = argparse.ArgumentParser(description="Synchronized strict filter for PASA CDS, PEP, and GFF3.")
    parser.add_argument("--cds", required=True, help="Input CDS FASTA")
    parser.add_argument("--pep", required=True, help="Input PEP FASTA")
    parser.add_argument("--gff", required=True, help="Input GFF3 file")
    parser.add_argument("--prefix", default="CM334_clean", help="Prefix for output files")
    args = parser.parse_args()

    print("[1/4] Parsing GFF3 relationships...", file=sys.stderr)
    transcript_to_gene, gene_to_transcripts = parse_gff3_relations(args.gff)
    all_transcripts_gff = set(transcript_to_gene.keys())

    print("[2/4] Validating sequences...", file=sys.stderr)
    cds_seqs = read_fasta(args.cds)
    pep_seqs = read_fasta(args.pep)
    
    # 汇总所有出现的转录本ID
    all_seq_ids = set(cds_seqs.keys()).union(set(pep_seqs.keys()))
    
    bad_transcripts = set()
    report_data = []

    # 逐一检查
    for t_id in all_seq_ids:
        t_errors = []
        
        # 检查 CDS
        if t_id in cds_seqs:
            t_errors.extend(check_cds(cds_seqs[t_id]))
        else:
            t_errors.append("Missing in CDS FASTA")
            
        # 检查 PEP
        if t_id in pep_seqs:
            t_errors.extend(check_pep(pep_seqs[t_id]))
        else:
            t_errors.append("Missing in PEP FASTA")
            
        if t_errors:
            bad_transcripts.add(t_id)
            for err in t_errors:
                gene_id = transcript_to_gene.get(t_id, "UnknownGene")
                report_data.append(f"{gene_id}\t{t_id}\t{err}")

    # 计算有效保留的转录本和基因
    valid_transcripts = all_seq_ids - bad_transcripts
    valid_genes = set()
    for t_id in valid_transcripts:
        if t_id in transcript_to_gene:
            valid_genes.add(transcript_to_gene[t_id])

    out_cds = f"{args.prefix}.cds.fa"
    out_pep = f"{args.prefix}.pep.fa"
    out_gff = f"{args.prefix}.gff3"
    out_report = f"{args.prefix}_qc_report.tsv"

    print("[3/4] Writing filtered FASTA and Report...", file=sys.stderr)
    
    # 写出报告
    with open(out_report, 'w') as f:
        f.write("Gene_ID\tTranscript_ID\tError_Details\n")
        f.write("\n".join(report_data) + "\n")

    # 写出干净的 FASTA
    def write_fasta(input_dict, valid_set, out_file):
        with open(out_file, 'w') as f:
            for t_id, seq in input_dict.items():
                if t_id in valid_set:
                    formatted_seq = '\n'.join([seq[i:i+80] for i in range(0, len(seq), 80)])
                    f.write(f">{t_id}\n{formatted_seq}\n")

    write_fasta(cds_seqs, valid_transcripts, out_cds)
    write_fasta(pep_seqs, valid_transcripts, out_pep)

    print("[4/4] Synchronizing and writing clean GFF3...", file=sys.stderr)
    # 写出干净的 GFF3
    with open(args.gff, 'r') as fin, open(out_gff, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                fout.write(line)
                continue
            
            parts = line.split('\t')
            if len(parts) < 9: 
                continue
                
            feat_type = parts[2]
            attrs = parts[8]
            id_match = re.search(r'ID=([^;\n]+)', attrs)
            parent_match = re.search(r'Parent=([^;\n]+)', attrs)
            feat_id = id_match.group(1) if id_match else None
            
            # GFF3 过滤核心逻辑
            keep_line = False
            
            if feat_type == 'gene' or feat_type == 'lincRNA_gene':
                if feat_id in valid_genes:
                    keep_line = True
            elif feat_type in ['mRNA', 'transcript']:
                if feat_id in valid_transcripts:
                    keep_line = True
            else:
                # 对于 CDS, exon, UTR 等子特征，检查其 Parent 是否在保留名单中
                if parent_match:
                    parents = parent_match.group(1).split(',')
                    # 只要有一个父级在 valid_transcripts 中就保留该行
                    if any(p in valid_transcripts for p in parents):
                        keep_line = True
            
            if keep_line:
                fout.write(line)

    # 打印总结
    print("\n" + "="*45)
    print(" 🎯 PASA Sync-Filter Summary")
    print("="*45)
    print(f"Total transcripts assessed : {len(all_seq_ids)}")
    print(f"Passed (Clean) transcripts : {len(valid_transcripts)}")
    print(f"Failed (Bad) transcripts   : {len(bad_transcripts)}")
    print(f"Total active Genes remain  : {len(valid_genes)}")
    print("-" * 45)
    print("Output Files:")
    print(f"  [Report] : {out_report}")
    print(f"  [CDS]    : {out_cds}")
    print(f"  [PEP]    : {out_pep}")
    print(f"  [GFF3]   : {out_gff}")

if __name__ == "__main__":
    main()
