"""Read project Ct, Figure 2/3 and microscope inputs without modifying the originals.
python Figure3_Inputs.py PROJECT_ROOT MAINFIGURE3_OUTPUT [PRISM_DIRECTORY]
Dependencies: openpyxl and Pillow. The third argument enables the old Prism cross-check.
"""
import csv, sys, re, hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
from openpyxl import load_workbook
from PIL import Image
root=Path(sys.argv[1]).resolve()
supp=Path(sys.argv[2]).resolve()/'Supplementary'
data=supp/'Figure_3_source_data'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write(name, records):
    with (data/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys())
        w.writeheader()
        w.writerows(records)
wb=load_workbook(root/'Data/定量.xlsx',read_only=True,data_only=False)
sh=wb['Sheet1']
raw=list(sh.values)
targets=[]
for i in range(12):
    gene='AAEL'+re.search(r'\d+',raw[i*8][1]).group().zfill(6)
    block=1 if i<3 else 25 if i<7 else 57
    for k in range(6):
        ri=i*8+1+k
        rr=block+k
        values=raw[ri]
        assert values[0]==raw[rr][0]==('吸血前-' if k<3 else '吸血后-')+str(k%3+1)
        obs=dict(gene=gene,group='NBF' if k<3 else 'BF',replicate=k%3+1,
                 target_row=ri+1,RPS17_row=rr+1)
        for part,ct in [('target',values[1:5]),('ref',raw[rr][9:13])]:
            assert len(ct)==4 and all(isinstance(x,(int,float)) and x>=0 for x in ct)
            obs.update({part+str(j+1):val for j,val in enumerate(ct)})
        targets.append(obs)
write('qPCR_wells.csv',targets)
genes=[r['gene'] for r in targets[::6]]
f8=read(supp/'Supplementary_File_8_Leading_edge_genes.csv')
f3=read(root/'MainFigure2/Supplementary/Supplementary_File_3_RNA.csv')
f4=read(root/'MainFigure2/Supplementary/Supplementary_File_4_Proteins.csv')
f1=read(root/'MainFigure1/Supplementary/Supplementary_File_1_Gene_membership.csv')
green={row['gene_id'] for row in f1 if row['figure_color']=='green'}
assert len(green)==1181
gaf='VectorBase-68_AaegyptiLVP_AGWG_GO.gaf.gz'
archive=(root/'Data'/gaf).read_bytes()
assert hashlib.sha256(archive).hexdigest()=='18daadc433a56d4ff6d293149c86f78febd3a82084368b46715f5bd7a0c67390'
rr={r['gene']:r['stat'] for r in f3 if r['in_2A_and_2B']=='TRUE' and r['gene'] in green}
pp={r['AAEL']:r['t'] for r in f4 if r['in_2D']=='TRUE' and r['AAEL'] in green}
assert len(rr)==1093 and len(pp)==693
write('green_ranks.csv',[dict(gene=g,RNA_Wald=rr.get(g,''),protein_t=pp.get(g,'')) for g in sorted(green)])
pr=read(root/'Data/Proteome.csv')
protein={r['Accession']:r for r in pr}
assert len(protein)==len(pr)
def oxphos(accession):
    return bool(re.search(r'\bko00190\b',protein[accession]['KEGG_Pathways']))
net={r['gene']:r for r in f8 if r['gene'] in genes}
rna={r['gene']:r for r in f3}
assert len(net)==len(set(genes))==12 and len(rna)==len(f3)
sel=[]
for gene in genes:
    assert net[gene]['shared']=='TRUE'
    rec={k:net[gene][k] for k in ['gene','module','RNA_log2FC','RNA_BH','protein_log2FC','protein_BH']}
    d=rna[gene]
    assert d['figure_color']==rec['module']
    for x,y in [('log2FoldChange','RNA_log2FC'),('padj','RNA_BH')]:
        assert abs(float(d[x])-float(rec[y]))<1e-9
    rec.update(RNA_SE=d['lfcSE'],RNA_raw_P=d['pvalue'],RNA_Wald=d['stat'],
               Accession=net[gene]['Accession'],OXPHOS=oxphos(net[gene]['Accession']))
    sel.append(rec)
write('omics_selection.csv',sel)
# Describe all retained proteins carrying the supplied KO pathway annotation.
# No restriction to qPCR candidates, directional effects or significant results.
audit=[]
shared={x['Accession']:x for x in f8 if x['shared']=='TRUE'}
for item in f4:
    acc=item['Accession']
    if item['retained']!='TRUE' or not oxphos(acc):
        continue
    gene=item['AAEL']
    match=rna.get(gene,{})
    if acc in shared:
        assert shared[acc]['gene']==gene
    audit.append(dict(Accession=acc,AAEL=gene,KEGG_Pathways=protein[acc]['KEGG_Pathways'],
                      module=item['figure_color'],shared_leading_edge=acc in shared,
                      in_reported_qPCR=gene in genes,
                      protein_log2FC=item['logFC'],protein_BH=item['adj.P.Val'],protein_call=item['Sig'],
                      RNA_log2FC=match.get('log2FoldChange',''),RNA_BH=match.get('padj',''),
                      RNA_call=match.get('Sig','')))
write('OXPHOS_annotation_check.csv',audit)
print('Retained proteins with ko00190:',len(audit))
meta=[]
seen=set()
for item in read(data/'ROI_vertices.csv'):
    sample=item['sample']
    if sample in seen:continue
    seen.add(sample)
    p=root/'Data'/'Mitochondria'/item['file']
    with Image.open(p) as im:
        xml=ET.fromstring(im.tag_v2[270])
        def tag(k):return xml.find('.//{*}'+k).attrib
        px=tag('Pixels')
        assert im.mode.startswith('I;16') and px['SizeC']=='1' and px['SizeZ']=='1' and im.n_frames==1
        assert tag('Channel')['Name']=='FITC' and abs(float(px['PhysicalSizeX'])-.65)<1e-6
        record={k:item[k] for k in ('sample','group','file','acquisition_label')}
        record.update(dict(tiff_datetime=im.tag_v2[306],mode=px['Type'],size_x=px['SizeX'],size_y=px['SizeY'],
            pixel_um=round(float(px['PhysicalSizeX']),4),channel=tag('Channel')['Name'],
            emission_nm=tag('Channel')['EmissionWavelength'],exposure_ms=round(float(tag('Plane')['ExposureTime']),4),
            gain=tag('Detector')['Gain'],objective=tag('Objective')['NominalMagnification'],
            instrument=tag('Microscope')['Model'],camera=tag('Detector')['Model'],
            label_check='review' if sample in ('BF2','BF3') else '',sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        meta.append(record)
write('image_key.csv',meta)
if len(sys.argv)>3:
    old=Path(sys.argv[3])
    tree=ET.parse(old/'组学验证定量结果.pzfx')
    cols=tree.findall('.//{*}Table/{*}YColumn')
    prism={c.find('{*}Title').text:[float(v.text) for v in c.findall('.//{*}d')] for c in cols}
    assert prism['Control']==[1,1,1]
    saved=list(load_workbook(root/'Data/定量.xlsx',read_only=True,data_only=True)['Sheet1'].values)
    compare=[]
    for i,g in enumerate(genes):
        for k in range(3):
            index=i*8+4+k
            a=prism[g][k]
            b=saved[index][8]
            compare.append(dict(gene=g,BF_rep=k+1,prism_value=a,excel_I_row=index+1,
                excel_cache=b,match_relative_tol_1e_5=abs(a-b)<=max(abs(a),abs(b))*1e-5,
                original_dCt_reference=str(raw[index][6]).lstrip('='),original_ddCt_reference=str(raw[index][7]).lstrip('=')))
    write('legacy_check.csv',compare)
    print('Prism vs. cached Excel at original sample order:',sum(x['match_relative_tol_1e_5'] for x in compare),'/ 36')
print(len(targets),'sample-target pairs;',len(meta),'images.')
