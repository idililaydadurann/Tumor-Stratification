!pip install pybiomart
!pip install omnipath
import pandas as pd
import numpy as np
import networkx as nx
from pybiomart import Dataset
import omnipath as op

dataset = Dataset(
    name='hsapiens_gene_ensembl',
    host='http://useast.ensembl.org'
)

master_mapping = dataset.query(attributes=['ensembl_gene_id','uniprotswissprot','hgnc_symbol','entrezgene_id','gene_biotype'])
master_mapping.columns = ['ensembl', 'uniprot', 'hgnc', 'entrez', 'biotype']
for col in master_mapping.columns:
    master_mapping[col] = master_mapping[col].astype(str).str.strip()
    master_mapping[col] = master_mapping[col].replace({"": np.nan,"NA": np.nan,"None": np.nan,"nan": np.nan,"<NA>": np.nan})
master_mapping = master_mapping.dropna(subset=['hgnc'])
master_mapping = master_mapping.drop_duplicates()
def make_id_mapper(mapping_df, from_id, to_id):
    mapping_clean = (
        mapping_df[[from_id, to_id]]
        .dropna(subset=[from_id, to_id])
        .drop_duplicates(subset=[from_id], keep='first')
    )
    lookup_dict = dict(zip(mapping_clean[from_id], mapping_clean[to_id]))

    def mapper(x):
        return lookup_dict.get(x, np.nan)

    return mapper
hgnc_to_entrez  = make_id_mapper(master_mapping, 'hgnc', 'entrez')
hgnc_to_uniprot = make_id_mapper(master_mapping, 'hgnc', 'uniprot')
hgnc_to_ensembl = make_id_mapper(master_mapping, 'hgnc', 'ensembl')
hgnc_to_biotype = make_id_mapper(master_mapping, 'hgnc', 'biotype')
uniprot_to_hgnc  = make_id_mapper(master_mapping, 'uniprot', 'hgnc')

!wget https://cbdm-01.zdv.uni-mainz.de/hippie/downloads/HIPPIE-2.3.mitab.txt.gz
!gzip -d HIPPIE-2.3.mitab.txt.gz
interactome_file = "/content/HIPPIE-2.3.mitab.txt"
interactome = pd.read_csv(interactome_file, sep="\t", low_memory=False)
interactome = interactome[['Gene Name Interactor A', 'Gene Name Interactor B', 'Confidence Value']].copy()
interactome.columns = ['protein1_hgnc', 'protein2_hgnc', 'confidence']
interactome['protein1_hgnc'] = interactome['protein1_hgnc'].astype(str).str.strip()
interactome['protein2_hgnc'] = interactome['protein2_hgnc'].astype(str).str.strip()
interactome['confidence'] = pd.to_numeric(interactome['confidence'], errors='coerce')
interactome['protein1_hgnc'] = interactome['protein1_hgnc'].replace({"": np.nan,"NA": np.nan,"None": np.nan,"nan": np.nan,"<NA>": np.nan})
interactome['protein2_hgnc'] = interactome['protein2_hgnc'].replace({"": np.nan,"NA": np.nan,"None": np.nan,"nan": np.nan,"<NA>": np.nan})
confidence_sets = [("all", 0),("mediumconf", 0.63),("highconf", 0.73)]
id_mappers = {'hgnc': None,'entrez': hgnc_to_entrez,'uniprot': hgnc_to_uniprot,'ensembl': hgnc_to_ensembl}
for label, cutoff in confidence_sets:
    df = interactome.copy()
    if label != "all":
        df = df[df['confidence'] >= cutoff].copy()
    df = df.dropna(subset=['protein1_hgnc', 'protein2_hgnc', 'confidence']).copy()
    df = df[df['protein1_hgnc'] != df['protein2_hgnc']].copy()
    df['cost'] = 1.5 - df['confidence']
    df['p1_sorted'] = df[['protein1_hgnc', 'protein2_hgnc']].min(axis=1)
    df['p2_sorted'] = df[['protein1_hgnc', 'protein2_hgnc']].max(axis=1)
    df = df.sort_values('confidence', ascending=False)
    df = df.drop_duplicates(subset=['p1_sorted', 'p2_sorted']).copy()
    df = df.drop(columns=['p1_sorted', 'p2_sorted']).reset_index(drop=True)
    df_all = df.copy()
    df_all['protein1_entrez'] = df_all['protein1_hgnc'].map(hgnc_to_entrez)
    df_all['protein2_entrez'] = df_all['protein2_hgnc'].map(hgnc_to_entrez)
    df_all['protein1_uniprot'] = df_all['protein1_hgnc'].map(hgnc_to_uniprot)
    df_all['protein2_uniprot'] = df_all['protein2_hgnc'].map(hgnc_to_uniprot)
    df_all['protein1_ensembl'] = df_all['protein1_hgnc'].map(hgnc_to_ensembl)
    df_all['protein2_ensembl'] = df_all['protein2_hgnc'].map(hgnc_to_ensembl)
    df_all['protein1_biotype'] = df_all['protein1_hgnc'].map(hgnc_to_biotype)
    df_all['protein2_biotype'] = df_all['protein2_hgnc'].map(hgnc_to_biotype)
    df_all.to_csv(f"/content/hippie_interactome_allID_{label}.txt", sep="\t", index=False)
    for id_type, mapper in id_mappers.items():
        tmp = df.copy()
        if id_type == 'hgnc':
            tmp['protein1'] = tmp['protein1_hgnc']
            tmp['protein2'] = tmp['protein2_hgnc']
        else:
            tmp['protein1'] = tmp['protein1_hgnc'].map(mapper)
            tmp['protein2'] = tmp['protein2_hgnc'].map(mapper)
        tmp['protein1_biotype'] = tmp['protein1_hgnc'].map(hgnc_to_biotype)
        tmp['protein2_biotype'] = tmp['protein2_hgnc'].map(hgnc_to_biotype)
        tmp = tmp.dropna(subset=['protein1', 'protein2']).copy() #after conv
        tmp = tmp[tmp['protein1'] != tmp['protein2']].copy()
        tmp['n1_sorted'] = tmp[['protein1', 'protein2']].min(axis=1)
        tmp['n2_sorted'] = tmp[['protein1', 'protein2']].max(axis=1)
        tmp = tmp.sort_values('confidence', ascending=False)
        tmp = tmp.drop_duplicates(subset=['n1_sorted', 'n2_sorted']).copy()
        tmp = tmp.drop(columns=['n1_sorted', 'n2_sorted']).reset_index(drop=True)
        out = tmp[['protein1', 'protein2', 'cost', 'protein1_biotype', 'protein2_biotype', 'confidence']].copy()
        out.to_csv(f"/content/hippie_interactome_{id_type}_{label}.txt", sep="\t", index=False)
        G = nx.from_pandas_edgelist(tmp, source='protein1', target='protein2', edge_attr=['confidence', 'cost'],create_using=nx.Graph())
        node_to_biotype = {}
        for _, row in tmp.iterrows():
            node_to_biotype[row['protein1']] = row['protein1_biotype']
            node_to_biotype[row['protein2']] = row['protein2_biotype']
        for node in G.nodes():
            biotype = node_to_biotype.get(node, "")
            G.nodes[node]['gene_biotype'] = "" if pd.isna(biotype) else str(biotype)
        for u, v, d in G.edges(data=True):
            d['confidence'] = float(d['confidence']) if pd.notna(d['confidence']) else ""
            d['cost'] = float(d['cost']) if pd.notna(d['cost']) else ""
        nx.write_graphml(G, f"/content/hippie_interactome_{id_type}_{label}.graphml", named_key_ids=True)
