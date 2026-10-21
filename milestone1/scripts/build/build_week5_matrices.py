"""Build Week 5 analysis matrices from the acquired public glioma datasets."""
from pathlib import Path
import csv, gzip, re
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[2]  # milestone1/ (script lives in milestone1/scripts/build/)
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'matrices'
OUT.mkdir(parents=True, exist_ok=True)

# CPTAC sample map: map PNNL acetylome aliquot columns onto stable patient case IDs.
mapfile = RAW/'cptac_gbm/GBM_Metadata_CancerCell2021/GBM_Metadata_CancerCell2021/S057_S048_CPTAC_GBM_Discovery_Cohort_TMT11_CaseID_SampleID_AliquotID_Map_Feb2021_r2.xlsx'
ws = load_workbook(mapfile, read_only=True, data_only=True).active
rows = list(ws.iter_rows(values_only=True))
header_idx = next(i for i,row in enumerate(rows) if row and str(row[0]).strip() == 'Batch')
headers = [str(x).strip() if x is not None else f'extra_{i}' for i,x in enumerate(rows[header_idx])]
mapdf = pd.DataFrame(rows[header_idx+1:], columns=headers).dropna(subset=['Aliquot ID'])
mapdf = mapdf[mapdf['Aliquot ID'].astype(str).str.startswith('CPT')].copy()
mapdf['Aliquot ID'] = mapdf['Aliquot ID'].astype(str).str.strip()
mapdf['Case ID (Participant ID)'] = mapdf['Case ID (Participant ID)'].astype(str).str.strip()
mapdf['Sample type'] = mapdf['Sample type'].astype(str).str.strip()
mapdf.to_csv(OUT/'cptac_aliquot_sample_map.csv', index=False)

# Site-level acetylation, as normalized TMT log ratios from the PDC protein assembly table.
sitepath = RAW/'cptac_gbm/CPTAC3_Glioblastoma_Multiforme_Acetylome.acetylsite.tmt11.tsv'
site = pd.read_csv(sitepath, sep='\t', low_memory=False)
quant_cols = [c for c in site.columns if c.endswith(' Log Ratio')]
alias_to_map = mapdf.drop_duplicates('Aliquot ID').set_index('Aliquot ID').to_dict('index')
features = ['Acetylsite','Peptide','Gene','Organism']
site_samples = []
for col in quant_cols:
    aliquot = col.removesuffix(' Log Ratio')
    meta = alias_to_map.get(aliquot)
    if not meta: continue
    case = meta.get('Case ID (Participant ID)')
    if not case or case in ('NA','nan','ref'): continue
    values = pd.to_numeric(site[col], errors='coerce')
    site_samples.append(pd.DataFrame({'case_id':case,'aliquot_id':aliquot,'sample_type':meta.get('Sample type',''), 'tmt_channel':meta.get('TMT channel',''), 'alias':meta.get('Alias',''), 'value':values, 'row':site.index}))
if not site_samples:
    raise RuntimeError('No acetylome quantitative columns matched the CPTAC aliquot map.')
slong = pd.concat(site_samples, ignore_index=True).merge(site[features].reset_index(names='row'), on='row', how='left')
slong['feature_id'] = 'acetyl:' + slong['Gene'].fillna('NA').astype(str) + ':' + slong['Acetylsite'].fillna('NA').astype(str)
# The matched matrix is defined on tumor cases with metabolomics measurements.
metpath = RAW/'cptac_gbm/Metabolome/Metabolome/metabolome_pnnl.v4.0.tsv.gz'
met = pd.read_csv(metpath, sep='\t', compression={'method':'gzip','mtime':0})  # mtime=0: byte-reproducible
met = met.rename(columns={met.columns[0]:'feature_id'}).set_index('feature_id')
met.columns = met.columns.astype(str)
# Ensure one patient-level acetylation row per case, using a mean only if the map exposes duplicate aliquots.
tumor_long = slong[slong['sample_type'].str.lower().eq('tumor')].copy()
sitewide = tumor_long.pivot_table(index='case_id', columns='feature_id', values='value', aggfunc='mean')
sitewide.columns = [str(c) for c in sitewide.columns]
matched = sorted(set(sitewide.index).intersection(met.columns))
if not matched:
    raise RuntimeError('No matched CPTAC cases between acetylome and metabolome matrices.')
metwide = met[matched].T
metwide.columns = ['metabolite:'+str(c) for c in metwide.columns]
combined = sitewide.loc[matched].join(metwide, how='inner')
combined.index.name = 'case_id'
combined.reset_index().to_csv(OUT/'cptac_matched_sample_feature_matrix.csv.gz', index=False, compression={'method':'gzip','mtime':0})  # mtime=0: byte-reproducible
# Sample-level metadata for same matched case set.
sample_meta = mapdf[mapdf['Case ID (Participant ID)'].isin(matched)].copy()
sample_meta = sample_meta[sample_meta['Sample type'].str.lower().eq('tumor')].drop_duplicates('Case ID (Participant ID)')
sample_meta = sample_meta.rename(columns={'Case ID (Participant ID)':'case_id','Parent Sample ID(s)':'parent_sample_ids','Aliquot ID':'aliquot_id','Sample type':'sample_type','TMT plex':'tmt_plex','TMT channel':'tmt_channel'})
sample_meta.to_csv(OUT/'cptac_matched_samples.csv', index=False)

# Metabolomics Workbench REST tables have one feature block followed by one row per sample.
def parse_mw_data(path, study_id):
    data=[]; block={}
    def flush():
        if 'metabolite_name' not in block: return
        feat = block.get('metabolite_id') or block.get('refmet_name') or block.get('metabolite_name')
        feat = f"{feat}|{block.get('metabolite_name','')}"
        for sid,val in block.get('_values',[]):
            try: value=float(val)
            except (TypeError,ValueError): value=float('nan')
            data.append({'study_id':study_id,'sample_id':str(sid),'feature_id':feat,'feature_name':block.get('metabolite_name',''),'refmet_name':block.get('refmet_name',''),'units':block.get('units',''),'value':value})
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            parts=line.rstrip('\r\n').split('\t',1)
            if len(parts)!=2: continue
            key,val=parts
            if key=='study_id':
                flush(); block={'_values':[]}
            elif re.fullmatch(r'\d+',key): block.setdefault('_values',[]).append((key,val))
            else: block[key]=val
    flush()
    return pd.DataFrame(data)

def parse_mw_factors(path, study_id):
    recs=[]; block={}
    def flush():
        if block.get('local_sample_id'):
            out={'study_id':study_id, **block}
            factors=out.pop('factors','')
            for item in factors.split(' | '):
                if ':' in item:
                    k,v=item.split(':',1); out['factor_'+k.strip().lower().replace(' ','_')]=v.strip()
            recs.append(out)
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            line=line.rstrip('\r\n')
            if not line:
                flush(); block={}; continue
            parts=line.split('\t',1)
            if len(parts)==2:
                if parts[0]=='study_id' and block: flush(); block={}
                block[parts[0]]=parts[1]
    flush()
    return pd.DataFrame(recs).drop_duplicates('local_sample_id')

mw_status=[]
mw_factors={}
for sid,folder,assay in [('ST005093','metabolomics_ST005093','metabolomics'),('ST005089','lipidomics_ST005089','lipidomics')]:
    d=parse_mw_data(RAW/folder/'data.tsv', sid)
    f=parse_mw_factors(RAW/folder/'factors.tsv', sid)
    if d.empty: raise RuntimeError(f'No parsed measurements for {sid}')
    matrix=d.pivot_table(index='sample_id',columns='feature_id',values='value',aggfunc='mean')
    matrix.index.name='sample_id'
    matrix.reset_index().to_csv(OUT/f'{sid}_{assay}_sample_feature_matrix.csv.gz',index=False,compression={'method':'gzip','mtime':0})  # mtime=0: byte-reproducible
    f.to_csv(OUT/f'{sid}_sample_factors.csv',index=False)
    mw_status.append((sid,len(f),matrix.shape[1]))
    mw_factors[sid]=f

# One cohort-aware sample index supports joins where IDs genuinely match. IDs remain scoped by study.
sample_parts=[]
for _,r in sample_meta.iterrows():
    sample_parts.append({'study_id':'CPTAC_GBM','sample_id':r.get('case_id'),'case_id':r.get('case_id'),'assay':'matched_acetylome_metabolome','sample_type':r.get('sample_type'),'tissue_region':'','idh_status':'','source_record':str(r.get('aliquot_id',''))})
mskfile=RAW/'mskcc_glioma_2019/glioma_mskcc_2019/data_clinical_sample.txt'
msk=pd.read_csv(mskfile,sep='\t',comment='#',dtype=str)
for _,r in msk.iterrows():
    sample_parts.append({'study_id':'glioma_mskcc_2019','sample_id':r.get('SAMPLE_ID'),'case_id':r.get('PATIENT_ID'),'assay':'clinical_mutation_CNA_SV','sample_type':r.get('SAMPLE_TYPE',''),'tissue_region':'','idh_status':'','source_record':r.get('SAMPLE_ID','')})
for sid, f in mw_factors.items():
    for _,r in f.iterrows():
        sample_parts.append({'study_id':sid,'sample_id':r.get('local_sample_id'),'case_id':'','assay':'metabolomics' if sid=='ST005093' else 'lipidomics','sample_type':r.get('sample_source',''),'tissue_region':'','idh_status':r.get('factor_idh_status',''),'source_record':r.get('mb_sample_id','')})
ivypath=RAW/'ivygap_GSE107559/GSE107559_ivygap_columns-samples.xlsx'
ivysheet=load_workbook(ivypath,read_only=True,data_only=True).active
ivrows=list(ivysheet.iter_rows(values_only=True))
ivy=pd.DataFrame(ivrows[1:],columns=ivrows[0])
for _,r in ivy.iterrows():
    sample_parts.append({'study_id':'GSE107559','sample_id':str(r.get('rna_well_id')),'case_id':str(r.get('tumor_name','')),'assay':'RNA-seq_FPKM','sample_type':r.get('study',''),'tissue_region':r.get('structure_abbreviation',''),'idh_status':'','source_record':r.get('study_structure_specimen_abbreviation','')})
sample_index=pd.DataFrame(sample_parts)
sample_index.to_csv(OUT/'cohort_sample_index.csv',index=False)

summary = [
    'Week 5 acquisition/build summary',
    f'CPTAC matched acetylome + metabolome: {len(matched)} GBM tumor cases; {sitewide.shape[1]} acetylsite features plus {metwide.shape[1]} measured metabolites.',
    f'CPTAC source coverage: {sitewide.shape[0]} tumor cases in acetylome, {len(met.columns)} measured sample columns in metabolomics, {len(matched)} overlapping cases retained in the matched matrix.',
    f'CPTAC source acetylation values are PDC TMT log ratios; metabolite values are kept in source scale (PNNL v4.0).',
    *[f'{sid}: {n} sample factor records; {nf} measured features in the generated matrix.' for sid,n,nf in mw_status],
    f'MSKCC 2019: {len(msk)} samples from {msk.PATIENT_ID.nunique()} patients in the cBioPortal sample table.',
    f'Ivy GAP: {len(ivy)} anatomically resolved RNA-seq samples in the sample key.',
    f'Combined cohort sample index: {len(sample_index)} rows, with sample IDs scoped by study.',
    'CPTAC matched matrix joins on the PDC case ID from the aliquot map; no cross-cohort patient matching is assumed.',
    'MSKCC 2019 archive contains clinical, somatic mutation, copy-number, and structural-variant data; public cBioPortal metadata reports zero RNA-seq samples.',
    'Ivy GAP processed FPKM matrix and sample/gene key files are downloaded separately; the GEO series matrix is metadata, not the expression matrix.',
    'GLASS files require a signed-in Synapse account for file download. Visium Dryad metadata is local, but its archive is multi-gigabyte and is not downloaded in this package.',
]
(OUT/'build_summary.txt').write_text('\n'.join(summary)+'\n')
print('\n'.join(summary))
