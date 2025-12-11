from Bio import Phylo
import pandas as pd
import argparse
from collections import defaultdict
import json

if __name__=="__main__":
    parser = argparse.ArgumentParser(description='Assign clades to a tree')
    parser.add_argument('--tree', type=str, help='Newick tree file')
    parser.add_argument('--metadata', type=str, help='metadata file with subtype information')
    parser.add_argument('--output', type=str, help='output file')
    parser.add_argument('--min-count', type=int, help='subtypes to ignore if they have fewer than this many samples', default=5)
    args = parser.parse_args()

    tree = Phylo.read(args.tree, 'newick')
    metadata = pd.read_csv(args.metadata, sep='\t', index_col=0)

    node_to_subtype = {x.Index: x.subtype for x in metadata.itertuples()} # 菌株ID -> 亚型
    nodes_by_subtype_all = defaultdict(list)

    # 根据亚型分组末端节点
    for node in tree.get_terminals():
        nodes_by_subtype_all[node_to_subtype[node.name]].append(node)

    # 校正末端节点数目过少的亚型
    nodes_by_subtype = defaultdict(list)
    for subtype, nodes in nodes_by_subtype_all.items():
        if len(nodes) >= args.min_count:
            nodes_by_subtype[subtype] = nodes
        else:
            nodes_by_subtype['other'].extend(nodes)

    # 修正末端节点数目过少的亚型的元信息
    for node in nodes_by_subtype['other']:
        node_to_subtype[node.name] = 'other'

    # 寻找某亚型的代表性clade
    clade_demarcations = {}
    for subtype, nodes in nodes_by_subtype.items():
        clade = tree.is_monophyletic(nodes) # 末端节点是否单源
        if clade:
            clade_demarcations[subtype] = clade
        else:
            clade_demarcations[subtype] = tree.common_ancestor(nodes) # 非单源，找共同祖先
            print("Subtype {} is not monophyletic".format(subtype))
        clade_demarcations[subtype].clade_label = subtype # 添加clade_type属性为<subtype>

    # 为所有节点添加clade信息
    for node in tree.find_clades(order = 'preorder'):
        node.clade = 'other'

    for node in tree.find_clades(order = 'preorder'):
        if hasattr(node, "clade_label"):
            node.clade = node.clade_label
            for child in node.find_clades():
                child.clade = node.clade_label

    # 输出所有节点的clade信息
    node_data = {'nodes': {}}
    for node in tree.find_clades(order = 'preorder'):
        if node.is_terminal():
            # 此处用元信息修正树末端的元信息
            if node.clade != node_to_subtype[node.name]:
                print("Node {} has clade {} but subtype {}".format(node.name, node.clade, node_to_subtype[node.name]))
                node.clade = node_to_subtype[node.name]

        datum = {'clade_membership': node.clade}
        if hasattr(node, 'clade_label'):
            datum['clade_annotation'] = node.clade_label
        node_data['nodes'][node.name] = datum # 节点名 -> clade信息


    with open(args.output, 'w') as f:
        json.dump(node_data, f, indent=2)