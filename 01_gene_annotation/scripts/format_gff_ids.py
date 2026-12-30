import sys

if len(sys.argv) < 3:
    print("Usage: python format_gff_ids.py <input.gff3> <output.gff3> [prefix]")
    sys.exit(1)

input_gff = sys.argv[1]
output_gff = sys.argv[2]

# 支持自定义前缀，默认保留 CM334_T2T 以兼容旧用法
prefix = sys.argv[3] if len(sys.argv) > 3 else "CM334_T2T"

id_map = {}
gene_counts = {}

with open(input_gff, 'r') as fin, open(output_gff, 'w') as fout:
    fout.write("##gff-version 3\n")
    for line in fin:
        if line.startswith('#'):
            continue

        parts = line.strip('\n').split('\t')
        if len(parts) != 9:
            continue

        chrom = parts[0]
        feat_type = parts[2]
        attributes = parts[8]

        # 将第 2 列统一改为规范的项目名称
        parts[1] = prefix
        
        # 解析属性字典
        attr_dict = {}
        for a in attributes.split(';'):
            if '=' in a:
                k, v = a.split('=', 1)
                attr_dict[k] = v
                
        old_id = attr_dict.get('ID', '')
        old_parent = attr_dict.get('Parent', '')
        
        # 提取染色体数字部分 (例如 "Chr09" -> "09")
        chr_num = chrom.replace('Chr', '')
        
        if feat_type == 'gene':
            # 初始化或递增计数器 (步长为 10)
            if chrom not in gene_counts:
                gene_counts[chrom] = 10
            else:
                gene_counts[chrom] += 10
                
            # 生成新基因ID: prefix + _ + 09 + g + 00010
            new_id = f"{prefix}_{chr_num}g{gene_counts[chrom]:05d}"
            id_map[old_id] = new_id
            attr_dict['ID'] = new_id
            attr_dict['Name'] = new_id
            
        elif feat_type in ['mRNA', 'transcript']:
            # 生成新转录本ID: CM334T2T09g00010.1
            parent_new_id = id_map.get(old_parent, old_parent)
            mrna_key = f"{parent_new_id}_mrna_count"
            count = id_map.get(mrna_key, 0) + 1
            id_map[mrna_key] = count
            
            new_id = f"{parent_new_id}.{count}"
            id_map[old_id] = new_id
            attr_dict['ID'] = new_id
            attr_dict['Parent'] = parent_new_id
            attr_dict['Name'] = new_id
            
        else:
            # 处理 exon, CDS, UTRs (挂载在转录本下)
            parent_new_id = id_map.get(old_parent, old_parent)
            attr_dict['Parent'] = parent_new_id
            
            feat_key = f"{parent_new_id}_{feat_type}_count"
            count = id_map.get(feat_key, 0) + 1
            id_map[feat_key] = count
            
            new_id = f"{parent_new_id}_{feat_type}{count}"
            attr_dict['ID'] = new_id

        # 重构第 9 列属性字符串，保持极致干净
        new_attrs = []
        for k in ['ID', 'Parent', 'Name']:
            if k in attr_dict:
                new_attrs.append(f"{k}={attr_dict[k]}")
                
        parts[8] = ";".join(new_attrs)
        fout.write("\t".join(parts) + "\n")
