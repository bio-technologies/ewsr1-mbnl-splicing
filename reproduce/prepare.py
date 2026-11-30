# Preparations: intermediate tables that are not stored in the repository and are made, with one program each, from the files
# downloaded as they are (reproduce/data.tsv) or from a source that needs an account (see SOURCES.md).
# reproduce.py, before the commands of a block, runs the preparations used by that block whose output files are missing.
# Each entry: nome (name), esce (output files), comandi (commands, in order), da (where the input comes from: the groups of
# reproduce/data.tsv, or the source), blocchi (the blocks that read the output), prima (preparations that must come first).
PREPARA = [
    dict(nome='sample_table', esce=['meta.parquet'], comandi=['python prepare_sample_table.py'], da='snaptron (samples.tsv)',
         blocchi=['c00', 'c13', 'c16', 'c17', 'c23'], prima=[]),
    dict(nome='tcga_ccle', esce=['dati/trascrittomica/tcga.parquet', 'dati/trascrittomica/ccle.parquet', 'dati/trascrittomica/labels.tsv'],
         comandi=['python prepare_tcga_ccle_expression.py'], da='espr', blocchi=['c09', 'c23'], prima=[]),
    dict(nome='lincs', esce=['dati/lincs_prep/kd_sh.npy', 'dati/lincs_prep/kd_sh.tsv', 'dati/lincs_prep/genes.tsv'], comandi=['python lincs_prepare.py'],
         da='lincs', blocchi=['c21'], prima=[]),
    dict(nome='ewing_samples', esce=['archs4_lines/ewing_meta.tsv'], comandi=['python archs4_ewing_samples.py'], da='base (ARCHS4)', blocchi=['c20', 'c22'], prima=[]),
    dict(nome='archs4_descriptions', esce=['nat/archs4_meta.parquet'], comandi=['python prepare_archs4_descriptions.py'], da='base (ARCHS4)', blocchi=['c06'], prima=[]),
    dict(nome='platform', esce=['dati/geo/gpl/GPL570.tsv'], comandi=['python prepare_platform_table.py GPL570'], da='geo (GPL570.annot.gz)', blocchi=[], prima=[]),
    dict(nome='survival_tables', esce=['survival/A_z.tsv.gz', 'survival/A_clin.tsv', 'survival/B_z.tsv.gz', 'survival/B_clin.tsv', 'survival/C_z.tsv.gz', 'survival/C_clin.tsv',
                                       'survival/doppioni.json', 'survival/common_genes.txt'],
         comandi=['python survival_prepare.py'], da='geo (GSE17679, GSE63157, GPL5175)', blocchi=['c12', 'c19', 'c21', 'c23'], prima=['platform']),
    dict(nome='pdx_counts', esce=['stjude/paz_Tumor.tsv', 'stjude/paz_Cells.tsv'], comandi=['python pdx_counts_prepare.py'], da='geo (GSE318841_RAW.tar)',
         blocchi=['c09', 'c21', 'c23'], prima=[]),
    dict(nome='culture_counts', esce=['ewing14/counts.npy', 'ewing14/samples.tsv', 'ewing14/genes.txt'], comandi=['python ewing14_mbnl_expression.py > ewing14/evaluate.log'],
         da='base (ARCHS4)', blocchi=['c05', 'c09', 'c10', 'c12'], prima=[]),
    dict(nome='master_regulator_tables', esce=['master_regulators/culture_counts.tsv.gz', 'master_regulators/culture_design.tsv', 'master_regulators/icgc_counts.tsv.gz', 'master_regulators/dsrct_tum_counts.tsv.gz', 'master_regulators/regulators.txt'],
         comandi=['python master_regulators_prepare.py'], da='base (ARCHS4), icgc, geo (GSE264741)', blocchi=['c18', 'c19', 'c21'], prima=['culture_counts']),
    dict(nome='stjude_cloud_tables', esce=['stjude_cloud/samples.tsv', 'stjude_cloud/A_counts.tsv', 'stjude_cloud/A_info.tsv', 'stjude_cloud/B_counts.tsv', 'stjude_cloud/B_info.tsv',
                                           'stjude_cloud/all_counts.tsv', 'stjude_cloud/dsrct_counts.tsv', 'stjude_cloud/dsrct_info.tsv'],
         comandi=['python stjude_cloud_prepare.py', 'python stjude_cloud_dsrct_prepare.py'], da='St. Jude Cloud (account needed)', blocchi=['c12', 'c19'], prima=[]),
    dict(nome='treehouse_tables', esce=['treehouse/sarcomi_all_genes.tsv', 'treehouse/dsrct_all_genes.tsv'],
         comandi=['python treehouse_extract_sarcomas.py', 'python treehouse_extract_dsrct.py'], da='treehouse', blocchi=['c12'], prima=[]),
]
