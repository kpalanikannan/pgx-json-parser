#!/usr/bin/env python3
"""parse_pharmcat.py v1.1.0 -- PharmCAT/research JSON to DuckDB-friendly Parquet."""
import argparse,csv,datetime as dt,glob,json,os,re,sys
from pathlib import Path
import pyarrow as pa, pyarrow.parquet as pq
V='1.1.2'; S=pa.string(); I=pa.int32(); B=pa.bool_(); LS=pa.list_(S)

def text(x):
 if x is None or isinstance(x,(dict,list)): return None
 x=str(x).strip(); return x or None
def bl(x): return x if isinstance(x,bool) else None
def li(x): return x if isinstance(x,list) else []
def objs(x): return [v for v in li(x) if isinstance(v,dict)]
def sl(x):
 if x is None:return []
 if not isinstance(x,list):x=[x]
 return [v if isinstance(v,str) else json.dumps(v,ensure_ascii=False,default=str) for v in x if v is not None]
def jt(x): return None if x is None else json.dumps(x,ensure_ascii=False,default=str) if isinstance(x,(dict,list)) else str(x)
def integer(x):
 try:return int(x)
 except:return None
def load(p):
 with open(p,encoding='utf8') as f:x=json.load(f)
 if not isinstance(x,dict):raise ValueError('JSON root must be an object')
 return x
def pvals(x):
 out=[]
 def one(v):
  if isinstance(v,str):return text(v)
  if isinstance(v,dict):
   for k in ('phenotype','name','value','label','term','display'):
    if text(v.get(k)):return text(v.get(k))
 for v in (x if isinstance(x,list) else [x] if x is not None else []):
  q=one(v)
  if q and q not in out:out.append(q)
 return out
def phen(d):
 out=pvals(d.get('phenotypes'))+pvals(d.get('phenotype'));return list(dict.fromkeys(out))
def status(p):
 if p is None:return 'NO_PHENOTYPE'
 q=p.strip().lower()
 if q in {'n/a','na','not applicable'}:return 'NOT_APPLICABLE'
 if q in {'indeterminate','unknown','no result','no call','not called','unknown/unknown'}:return 'INDETERMINATE'
 return 'CALLED'
def harm(p):
 if p is None:return None
 m=re.match(r'^\s*[-+]?\d+(?:\.\d+)?\s*\((.+)\)\s*$',p);return m.group(1).strip() if m else p

def geneobjs(g):
 marks={'geneSymbol','gene','recommendationDiplotypes','sourceDiplotypes','variants','callSource','phased'}
 def isg(x):return isinstance(x,dict) and bool(marks&set(x))
 if isinstance(g,list):
  for x in g:
   if isg(x):yield text(x.get('phenotypeSource')) or 'UNSPECIFIED',text(x.get('geneSymbol')) or text(x.get('gene')),x,'list'
 elif isinstance(g,dict):
  for k,a in g.items():
   if isg(a):yield text(a.get('phenotypeSource')) or 'UNSPECIFIED',k,a,'ungrouped';continue
   if not isinstance(a,dict):continue
   for k2,b in a.items():
    if isg(b):yield k,k2,b,'source_grouped';continue
    if isinstance(b,dict):
     for k3,c in b.items():
      if isg(c):yield k,k3,c,'nested'

def allele(a):
 if isinstance(a,dict):return text(a.get('name')),text(a.get('function')),text(a.get('activityValue'))
 return text(a),None,None

def callparts(c):return [x for x in re.split(r'[|/]',c or '') if x]
def vmetrics(vs):
 n=nc=nr=0
 for v in objs(vs):
  n+=1;c=text(v.get('call'));w=text(v.get('wildtypeAllele'));a=callparts(c)
  if not a or all(x=='.' for x in a):nc+=1
  elif w and any(x!=w for x in a):nr+=1
 return n,nc,nr

SC={}
SC['gene_calls']=pa.schema([(x,S) for x in ['sample_id','report_file','layout','guideline_source','gene','chromosome','call_source']]+[('phased',B),('effectively_phased',B),('has_undocumented_variations',B),('uncalled_haplotypes',S),('n_messages',I),('message_types',S),('n_positions',I),('n_positions_no_call',I),('n_positions_non_reference',I),('diplotype_origin',S),('diplotype_rank',I),('n_diplotypes',I)]+[(x,S) for x in ['diplotype','allele1','allele1_function','allele1_activity','allele2','allele2_function','allele2_activity','phenotype','phenotype_harmonised','phenotype_status']]+[('n_phenotypes',I)]+[(x,S) for x in ['activity_score','phenotype_data_source']]+[('inferred',B),('combination',B),('outside_phenotype',B)])
SC['drug_recs']=pa.schema([(x,S) for x in ['sample_id','report_file','annotation_source','drug','drug_id','guideline_id','guideline_name']]+[('annotation_index',I)]+[(x,S) for x in ['gene','phenotype','lookup_key','population','classification','recommendation','implications']]+[('dosing_information',B),('alternate_drug_available',B),('other_prescribing_guidance',B)])
SC['apoe']=pa.schema([('sample_id',S),('research_file_present',B),('apoe_homozygous',B),('apoe_heterozygous',B),('apoe_status',S),('apoe_error',S)])
SC['manifest']=pa.schema([(x,S) for x in ['sample_id','batch_id','report_files']]+[('n_report_files',I),('research_file',S),('status',S),('warnings',S),('errors',S),('layout',S)]+[(x,S) for x in ['pharmcat_version','cpic_version','dpwg_version','report_title','report_timestamp']]+[(x,I) for x in ['n_genes','n_genes_with_phenotype','n_gene_rows','n_drug_rows','n_variant_rows','n_unmapped_fields']]+[('apoe_status',S),('parser_version',S),('parsed_at',S)])
CTX=[('sample_id',S),('report_file',S)]
DIP=[(x,S) for x in ['label','gene_in_diplotype','allele1_name','allele1_gene','allele1_function','allele1_activity_value']]+[('allele1_reference',B)]+[(x,S) for x in ['allele2_name','allele2_gene','allele2_function','allele2_activity_value']]+[('allele2_reference',B),('phenotypes',LS),('lookup_key',LS),('activity_score',S),('phenotype_data_source',S),('inferred',B),('combination',B),('outside_phenotype',B),('outside_phenotype_mismatch',S),('outside_activity_score',B),('outside_activity_score_mismatch',S),('variant',S)]
MSG=[(x,S) for x in ['rule_name','rule_version','exception_type','message','match_gene','match_variant']]+[(x,LS) for x in ['match_drugs','match_dips','match_haps_called','match_haps_missing','match_variants_missing']]
VAR=[('chromosome',S),('position',pa.int64()),('rsid',S),('call',S),('wildtype_allele',S),('alleles',LS),('phased',B),('has_undocumented_variations',B),('warnings',LS),('is_no_call',B),('is_non_reference',B)]
SC.update({
'reports':pa.schema(CTX+[(x,S) for x in ['title','timestamp','pharmcat_version','cpic_version','dpwg_version']]+[('n_report_messages',I)]),
'genes':pa.schema(CTX+[(x,S) for x in ['guideline_source','gene','layout','chromosome','allele_definition_version','allele_definition_source','phenotype_version','phenotype_source','call_source']]+[('phased',B),('effectively_phased',B),('has_undocumented_variations',B),('treat_undocumented_variations_as_reference',B),('uncalled_haplotypes',LS)]+[(x,I) for x in ['n_related_drugs','n_messages','n_variants','n_variants_of_interest','n_recommendation_diplotypes','n_source_diplotypes','n_matcher_component_haplotypes','n_matcher_homozygous_component_haplotypes']]),
'gene_diplotypes':pa.schema(CTX+[(x,S) for x in ['guideline_source','gene','diplotype_type']]+[('rank',I)]+DIP),
'variants':pa.schema(CTX+[(x,S) for x in ['guideline_source','gene','variant_type']]+VAR),
'gene_related_drugs':pa.schema(CTX+[(x,S) for x in ['guideline_source','gene','drug_id','drug_name']]),
'messages':pa.schema(CTX+[('scope',S),('guideline_source',S),('gene',S),('annotation_source',S),('drug',S),('guideline_index',I),('annotation_index',I),('rank',I)]+MSG),
'drug_annotations':pa.schema(CTX+[(x,S) for x in ['annotation_source','drug']]+[('guideline_index',I),('guideline_id',S),('annotation_index',I)]+[(x,S) for x in ['population','classification','recommendation']]+[('implications',LS),('highlighted_variants',LS),('dosing_information',B),('alternate_drug_available',B),('other_prescribing_guidance',B),('genes',LS)]+[(x,S) for x in ['phenotypes_json','lookup_key_json','activity_score_json']]+[('n_genotypes',I),('n_messages',I)]),
'annotation_gene_values':pa.schema(CTX+[(x,S) for x in ['annotation_source','drug']]+[('guideline_index',I),('annotation_index',I)]+[(x,S) for x in ['gene','phenotype','lookup_key','activity_score']]),
'annotation_diplotypes':pa.schema(CTX+[(x,S) for x in ['annotation_source','drug']]+[('guideline_index',I),('annotation_index',I),('genotype_index',I),('rank',I)]+DIP),
'ref_drugs':pa.schema([(x,S) for x in ['cpic_version','annotation_source','drug','drug_id','source','version']]+[('urls',LS),('variants_json',S),('n_guidelines',I),('n_citations',I)]),
'ref_guidelines':pa.schema([(x,S) for x in ['cpic_version','annotation_source','drug']]+[('guideline_index',I)]+[(x,S) for x in ['guideline_id','name','source','url','version']]),
'ref_citations':pa.schema([(x,S) for x in ['cpic_version','annotation_source','drug']]+[('rank',I)]+[(x,S) for x in ['pmid','title','journal']]+[('year',I),('authors',LS),('same_as',S)]),
'research':pa.schema([('sample_id',S),('research_file',S),('json_path',S),('value_type',S),('value',S)]),
'unmapped_fields':pa.schema([('sample_id',S),('source_file',S),('json_path',S),('value_type',S),('value_json',S)])})
FULL=['reports','genes','gene_diplotypes','variants','gene_related_drugs','messages','drug_annotations','annotation_gene_values','annotation_diplotypes','ref_drugs','ref_guidelines','ref_citations','research','unmapped_fields']
REF={'ref_drugs':['cpic_version','annotation_source','drug'],'ref_guidelines':['cpic_version','annotation_source','drug','guideline_index'],'ref_citations':['cpic_version','annotation_source','drug','rank']}
KR={'title','timestamp','pharmcatVersion','cpicVersion','dpwgVersion','genes','drugs','messages'}
KG={'alleleDefinitionVersion','alleleDefinitionSource','phenotypeVersion','phenotypeSource','geneSymbol','gene','chr','chromosome','phased','effectivelyPhased','callSource','uncalledHaplotypes','messages','relatedDrugs','sourceDiplotypes','matcherComponentHaplotypes','matcherHomozygousComponentHaplotypes','recommendationDiplotypes','variants','variantsOfInterest','hasUndocumentedVariations','treatUndocumentedVariationsAsReference','phenotype','phenotypes'}
KD={'allele1','allele2','gene','phenotypes','phenotype','outsidePhenotype','outsidePhenotypeMismatch','activityScore','outsideActivityScore','outsideActivityScoreMismatch','variant','lookupKey','label','inferred','combination','phenotypeDataSource','diplotype'}
KA={'gene','name','function','reference','activityValue'};KV={'gene','chromosome','position','dbSnpId','call','alleles','phased','wildtypeAllele','hasUndocumentedVariations','warnings'}
KM={'rule_name','version','matches','exception_type','message'};KMT={'gene','hapsCalled','hapsMissing','variantsMissing','variant','dips','drugs'}
KDR={'name','id','source','version','messages','variants','urls','citations','guidelines'};KGL={'id','name','source','version','url','annotations'}
KAN={'implications','drugRecommendation','classification','activityScore','population','genotypes','messages','highlightedVariants','dosingInformation','alternateDrugAvailable','otherPrescribingGuidance','phenotypes','lookupKey'};KGT={'diplotypes'};KC={'_sameAs','authors','journal','pmid','title','year'};KRD={'id','name'}
class C:
 def __init__(self,s,f):self.s=s;self.f=f;self.r={t:[] for t in FULL}
 def add(self,t,**k):self.r[t].append(k if t.startswith('ref_') else {'sample_id':self.s,'report_file':self.f,**k})
 def ck(self,o,known,p):
  if isinstance(o,dict):
   for k,v in o.items():
    if k not in known:self.r['unmapped_fields'].append({'sample_id':self.s,'source_file':self.f,'json_path':p+'.'+k,'value_type':type(v).__name__,'value_json':json.dumps(v,ensure_ascii=False,default=str)[:20000]})
def dip(c,d,p):
 c.ck(d,KD,p);z={}
 for n in ('1','2'):
  a=d.get('allele'+n)
  if isinstance(a,dict):c.ck(a,KA,p+'.allele'+n);z.update({f'allele{n}_name':text(a.get('name')),f'allele{n}_gene':text(a.get('gene')),f'allele{n}_function':text(a.get('function')),f'allele{n}_activity_value':text(a.get('activityValue')),f'allele{n}_reference':bl(a.get('reference'))})
  else:z[f'allele{n}_name']=text(a)
 z.update(label=text(d.get('label')) or text(d.get('diplotype')),gene_in_diplotype=text(d.get('gene')),phenotypes=phen(d),lookup_key=sl(d.get('lookupKey')),activity_score=text(d.get('activityScore')),phenotype_data_source=text(d.get('phenotypeDataSource')),inferred=bl(d.get('inferred')),combination=bl(d.get('combination')),outside_phenotype=bl(d.get('outsidePhenotype')),outside_phenotype_mismatch=jt(d.get('outsidePhenotypeMismatch')),outside_activity_score=bl(d.get('outsideActivityScore')),outside_activity_score_mismatch=jt(d.get('outsideActivityScoreMismatch')),variant=jt(d.get('variant')));return z
def msg(c,m,p):
 c.ck(m,KM,p);q=m.get('matches') if isinstance(m.get('matches'),dict) else {};c.ck(q,KMT,p+'.matches');return {'rule_name':text(m.get('rule_name')),'rule_version':text(m.get('version')),'exception_type':text(m.get('exception_type')),'message':text(m.get('message')),'match_gene':text(q.get('gene')),'match_variant':jt(q.get('variant')),'match_drugs':sl(q.get('drugs')),'match_dips':sl(q.get('dips')),'match_haps_called':sl(q.get('hapsCalled')),'match_haps_missing':sl(q.get('hapsMissing')),'match_variants_missing':sl(q.get('variantsMissing'))}
def vr(c,v,p):
 c.ck(v,KV,p);call=text(v.get('call'));w=text(v.get('wildtypeAllele'));a=callparts(call);no=not a or all(x=='.' for x in a);return {'chromosome':text(v.get('chromosome')),'position':integer(v.get('position')),'rsid':text(v.get('dbSnpId')),'call':call,'wildtype_allele':w,'alleles':sl(v.get('alleles')),'phased':bl(v.get('phased')),'has_undocumented_variations':bl(v.get('hasUndocumentedVariations')),'warnings':sl(v.get('warnings')),'is_no_call':no,'is_non_reference':None if no or not w else any(x!=w for x in a)}

def full(s,f,r):
 c=C(s,f);c.ck(r,KR,'$');cv=text(r.get('cpicVersion'));rm=objs(r.get('messages'));c.add('reports',title=text(r.get('title')),timestamp=text(r.get('timestamp')),pharmcat_version=text(r.get('pharmcatVersion')),cpic_version=cv,dpwg_version=text(r.get('dpwgVersion')),n_report_messages=len(rm))
 for i,m in enumerate(rm,1):c.add('messages',scope='report',rank=i,**msg(c,m,'$.messages[]'))
 for src,gk,g,layout in geneobjs(r.get('genes')):
  gn=text(g.get('geneSymbol')) or text(g.get('gene')) or text(gk);p=f'$.genes.{src}.{gn}';c.ck(g,KG,p);key={'guideline_source':src,'gene':gn};groups={'recommendation':'recommendationDiplotypes','source':'sourceDiplotypes','matcher_component':'matcherComponentHaplotypes','matcher_homozygous_component':'matcherHomozygousComponentHaplotypes'};counts={}
  for typ,field in groups.items():
   a=objs(g.get(field));counts[typ]=len(a)
   for rank,d in enumerate(a,1):c.add('gene_diplotypes',**key,diplotype_type=typ,rank=rank,**dip(c,d,p+'.'+field+'[]'))
  for typ,field in [('variant','variants'),('variant_of_interest','variantsOfInterest')]:
   for v in objs(g.get(field)):c.add('variants',**key,variant_type=typ,**vr(c,v,p+'.'+field+'[]'))
  rd=objs(g.get('relatedDrugs'))
  for d in rd:c.ck(d,KRD,p+'.relatedDrugs[]');c.add('gene_related_drugs',**key,drug_id=text(d.get('id')),drug_name=text(d.get('name')))
  gm=objs(g.get('messages'))
  for i,m in enumerate(gm,1):c.add('messages',scope='gene',**key,rank=i,**msg(c,m,p+'.messages[]'))
  c.add('genes',**key,layout=layout,chromosome=text(g.get('chr')) or text(g.get('chromosome')),allele_definition_version=text(g.get('alleleDefinitionVersion')),allele_definition_source=text(g.get('alleleDefinitionSource')),phenotype_version=text(g.get('phenotypeVersion')),phenotype_source=text(g.get('phenotypeSource')),call_source=text(g.get('callSource')),phased=bl(g.get('phased')),effectively_phased=bl(g.get('effectivelyPhased')),has_undocumented_variations=bl(g.get('hasUndocumentedVariations')),treat_undocumented_variations_as_reference=bl(g.get('treatUndocumentedVariationsAsReference')),uncalled_haplotypes=sl(g.get('uncalledHaplotypes')),n_related_drugs=len(rd),n_messages=len(gm),n_variants=len(objs(g.get('variants'))),n_variants_of_interest=len(objs(g.get('variantsOfInterest'))),n_recommendation_diplotypes=counts['recommendation'],n_source_diplotypes=counts['source'],n_matcher_component_haplotypes=counts['matcher_component'],n_matcher_homozygous_component_haplotypes=counts['matcher_homozygous_component'])
 drugs=r.get('drugs') if isinstance(r.get('drugs'),dict) else {}
 for src,dm in drugs.items():
  if not isinstance(dm,dict):continue
  for dk,d in dm.items():
   if not isinstance(d,dict):continue
   dn=text(d.get('name')) or dk;p=f'$.drugs.{src}.{dn}';c.ck(d,KDR,p);key={'annotation_source':src,'drug':dn};gls=objs(d.get('guidelines'));cts=objs(d.get('citations'));c.add('ref_drugs',cpic_version=cv,**key,drug_id=text(d.get('id')),source=text(d.get('source')),version=text(d.get('version')),urls=sl(d.get('urls')),variants_json=jt(d.get('variants')),n_guidelines=len(gls),n_citations=len(cts))
   for rank,z in enumerate(cts,1):c.ck(z,KC,p+'.citations[]');c.add('ref_citations',cpic_version=cv,**key,rank=rank,pmid=text(z.get('pmid')),title=text(z.get('title')),journal=text(z.get('journal')),year=integer(z.get('year')),authors=sl(z.get('authors')),same_as=text(z.get('_sameAs')))
   for i,m in enumerate(objs(d.get('messages')),1):c.add('messages',scope='drug',**key,rank=i,**msg(c,m,p+'.messages[]'))
   for gi,g in enumerate(gls):
    c.ck(g,KGL,p+'.guidelines[]');gid=text(g.get('id'));c.add('ref_guidelines',cpic_version=cv,**key,guideline_index=gi,guideline_id=gid,name=text(g.get('name')),source=text(g.get('source')),url=text(g.get('url')),version=text(g.get('version')))
    for ai,a in enumerate(objs(g.get('annotations'))):
     pp=p+'.guidelines[].annotations[]';c.ck(a,KAN,pp);ak={**key,'guideline_index':gi,'annotation_index':ai};ph=a.get('phenotypes') if isinstance(a.get('phenotypes'),dict) else {};lk=a.get('lookupKey') if isinstance(a.get('lookupKey'),dict) else {};sc=a.get('activityScore') if isinstance(a.get('activityScore'),dict) else {};gns=list(dict.fromkeys(list(ph)+list(lk)+list(sc)))
     for gn in gns:c.add('annotation_gene_values',**ak,gene=gn,phenotype=text(ph.get(gn)),lookup_key=text(lk.get(gn)),activity_score=text(sc.get(gn)))
     gs=objs(a.get('genotypes'))
     for ti,z in enumerate(gs):
      c.ck(z,KGT,pp+'.genotypes[]')
      for rank,dipx in enumerate(objs(z.get('diplotypes')),1):c.add('annotation_diplotypes',**ak,genotype_index=ti,rank=rank,**dip(c,dipx,pp+'.genotypes[].diplotypes[]'))
     am=objs(a.get('messages'))
     for rank,m in enumerate(am,1):c.add('messages',scope='annotation',**ak,rank=rank,**msg(c,m,pp+'.messages[]'))
     c.add('drug_annotations',**ak,guideline_id=gid,population=text(a.get('population')),classification=text(a.get('classification')),recommendation=text(a.get('drugRecommendation')),implications=sl(a.get('implications')),highlighted_variants=sl(a.get('highlightedVariants')),dosing_information=bl(a.get('dosingInformation')),alternate_drug_available=bl(a.get('alternateDrugAvailable')),other_prescribing_guidance=bl(a.get('otherPrescribingGuidance')),genes=gns,phenotypes_json=jt(ph),lookup_key_json=jt(lk),activity_score_json=jt(sc),n_genotypes=len(gs),n_messages=len(am))
 return c.r

def curated_genes(s,f,r):
 out=[];layouts=set()
 for src,gk,g,layout in geneobjs(r.get('genes')):
  layouts.add(layout);gn=text(g.get('geneSymbol')) or text(g.get('gene')) or text(gk);ms=objs(g.get('messages'));n,nc,nr=vmetrics(g.get('variants'));base={'sample_id':s,'report_file':f,'layout':layout,'guideline_source':src,'gene':gn,'chromosome':text(g.get('chr')) or text(g.get('chromosome')),'call_source':text(g.get('callSource')),'phased':bl(g.get('phased')),'effectively_phased':bl(g.get('effectivelyPhased')),'has_undocumented_variations':bl(g.get('hasUndocumentedVariations')),'uncalled_haplotypes':';'.join(sl(g.get('uncalledHaplotypes'))) or None,'n_messages':len(ms),'message_types':';'.join(filter(None,[text(m.get('exception_type')) for m in ms])) or None,'n_positions':n,'n_positions_no_call':nc,'n_positions_non_reference':nr}
  rec=objs(g.get('recommendationDiplotypes'));sd=objs(g.get('sourceDiplotypes'));origin=None;ds=[]
  if rec and any(phen(d) for d in rec):origin,ds='recommendationDiplotypes',rec
  elif sd and any(phen(d) for d in sd):origin,ds='sourceDiplotypes',sd
  elif rec:origin,ds='recommendationDiplotypes',rec
  elif sd:origin,ds='sourceDiplotypes',sd
  elif phen(g):origin,ds='gene_object',[g]
  if not ds:out.append({**base,'n_diplotypes':0,'n_phenotypes':0,'phenotype_status':'NO_DIPLOTYPE'})
  for rank,d in enumerate(ds,1):
   a1,f1,v1=allele(d.get('allele1'));a2,f2,v2=allele(d.get('allele2'));ps=phen(d) or [None]
   for p in ps:out.append({**base,'diplotype_origin':origin,'diplotype_rank':rank,'n_diplotypes':len(ds),'diplotype':text(d.get('label')) or text(d.get('diplotype')),'allele1':a1,'allele1_function':f1,'allele1_activity':v1,'allele2':a2,'allele2_function':f2,'allele2_activity':v2,'phenotype':p,'phenotype_harmonised':harm(p),'phenotype_status':status(p),'n_phenotypes':0 if p is None else len(ps),'activity_score':text(d.get('activityScore')),'phenotype_data_source':text(d.get('phenotypeDataSource')) or src,'inferred':bl(d.get('inferred')),'combination':bl(d.get('combination')),'outside_phenotype':bl(d.get('outsidePhenotype'))})
 return out,layouts

def curated_drugs(s,f,r):
 out=[]
 for src,dm in (r.get('drugs') or {}).items():
  if not isinstance(dm,dict):continue
  for dk,d in dm.items():
   for g in objs(d.get('guidelines')):
    for i,a in enumerate(objs(g.get('annotations'))):
     ph=a.get('phenotypes') if isinstance(a.get('phenotypes'),dict) else {};lk=a.get('lookupKey') if isinstance(a.get('lookupKey'),dict) else {}
     for gn in list(ph) or [None]:out.append({'sample_id':s,'report_file':f,'annotation_source':src,'drug':text(d.get('name')) or dk,'drug_id':text(d.get('id')),'guideline_id':text(g.get('id')),'guideline_name':text(g.get('name')),'annotation_index':i,'gene':gn,'phenotype':text(ph.get(gn)) if gn else None,'lookup_key':text(lk.get(gn)) if gn else None,'population':text(a.get('population')),'classification':text(a.get('classification')),'recommendation':text(a.get('drugRecommendation')),'implications':' | '.join(sl(a.get('implications'))) or None,'dosing_information':bl(a.get('dosingInformation')),'alternate_drug_available':bl(a.get('alternateDrugAvailable')),'other_prescribing_guidance':bl(a.get('otherPrescribingGuidance'))})
 return out

def apoe(s,p):
 row={'sample_id':s,'research_file_present':bool(p),'apoe_homozygous':None,'apoe_heterozygous':None,'apoe_status':'Not Found','apoe_error':None}
 if not p:return row,'research_drugs.json missing; APOE marked as Not Found'
 try:d=load(p).get('apoeIsoformDetails')
 except Exception as e:row.update(apoe_status='Parse Error',apoe_error=str(e));return row,None
 if not isinstance(d,dict):return row,'apoeIsoformDetails absent/invalid; APOE marked as Not Found'
 h=bl(d.get('isHomozygousPresent'));e=bl(d.get('isHeterozygousPresent'));row.update(apoe_homozygous=h,apoe_heterozygous=e)
 row['apoe_status']='Homozygous and Heterozygous Present' if h and e else 'Homozygous Present' if h else 'Heterozygous Present' if e else 'Not Present' if h is False and e is False else 'Not Found';return row,None

def research(s,p):
 out=[]
 def walk(x,path):
  if isinstance(x,dict):
   if not x:out.append((path,'dict','{}'))
   for k,v in x.items():walk(v,path+'.'+k)
  elif isinstance(x,list):
   if not x:out.append((path+'[]','list','[]'))
   for i,v in enumerate(x):walk(v,f'{path}[{i}]')
  else:out.append((path,type(x).__name__,None if x is None else str(x)))
 walk(load(p),'$');return [{'sample_id':s,'research_file':Path(p).name,'json_path':a,'value_type':b,'value':c} for a,b,c in out]
def usable(p):return bool(p) and Path(p).name!='NO_FILE' and Path(p).is_file()
def write(rows,t,p,fmt='parquet'):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tab=pa.Table.from_pylist(rows,schema=SC[t]);pq.write_table(tab,p,compression='zstd') if fmt=='parquet' else tab.to_pandas().to_csv(p,index=False)

def jobs(a):
 j={}
 with open(a.manifest,newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   s=text(r.get('sample_id'));x=j.setdefault(s,[[],None]);x[0]+=[z.strip() for z in (r.get('report_json') or '').split(';') if z.strip()];q=text(r.get('research_json'));x[1]=q if q and Path(q).name!='NO_FILE' else x[1]
 return [(s,*x) for s,x in j.items()]
def parse(a):
 out={t:[] for t in ['gene_calls','drug_recs','apoe','manifest']+FULL}
 for s,reps,rp in jobs(a):
  warn=[];err=[];layouts=set();vers={};present=[p for p in reps if usable(p)]
  for p in reps:
   if not usable(p):err.append(Path(p).name+': file not found')
  for p in present:
   fn=Path(p).name
   try:
    r=load(p)
    for k,n in [('pharmcatVersion','pharmcat_version'),('cpicVersion','cpic_version'),('dpwgVersion','dpwg_version'),('title','report_title'),('timestamp','report_timestamp')]:
     if text(r.get(k)):vers.setdefault(n,[]);vers[n]+=([] if text(r.get(k)) in vers[n] else [text(r.get(k))])
    g,lay=curated_genes(s,fn,r);layouts|=lay;g=[x for x in g if x.get('gene')!='APOE'];out['gene_calls']+=g;out['drug_recs']+=curated_drugs(s,fn,r)
    if a.detail=='full':
     z=full(s,fn,r)
     for t in FULL:out[t]+=z[t]
   except Exception as e:err.append(f'{fn}: {type(e).__name__}: {e}')
  ar,aw=apoe(s,rp if usable(rp) else None);out['apoe'].append(ar)
  if aw:warn.append(aw)
  if a.detail=='full' and usable(rp):out['research']+=research(s,rp)
  um=[x for x in out['unmapped_fields'] if x['sample_id']==s]
  if um:warn.append(f'{len(um)} unmapped JSON fields kept in unmapped_fields')
  gs={x['gene'] for x in out['gene_calls'] if x['sample_id']==s and x.get('gene')};gp={x['gene'] for x in out['gene_calls'] if x['sample_id']==s and x.get('phenotype_status')=='CALLED'};st='ERROR' if err else 'WARN' if warn else 'OK'
  out['manifest'].append({'sample_id':s,'batch_id':a.batch_id,'report_files':';'.join(Path(p).name for p in reps),'n_report_files':len(present),'research_file':Path(rp).name if usable(rp) else None,'status':st,'warnings':'; '.join(warn) or None,'errors':'; '.join(err) or None,'layout':';'.join(sorted(layouts)) or None,**{k:' | '.join(v) for k,v in vers.items()},'n_genes':len(gs),'n_genes_with_phenotype':len(gp),'n_gene_rows':sum(x['sample_id']==s for x in out['gene_calls']),'n_drug_rows':sum(x['sample_id']==s for x in out['drug_recs']),'n_variant_rows':sum(x['sample_id']==s for x in out['variants']),'n_unmapped_fields':len(um),'apoe_status':ar['apoe_status'],'parser_version':V,'parsed_at':dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')})
 if a.detail=='full':
  for t,keys in REF.items():
   seen=set();z=[]
   for r in out[t]:
    k=tuple(r.get(x) for x in keys)
    if k not in seen:seen.add(k);z.append(r)
   out[t]=z
 tables=['gene_calls','drug_recs','apoe','manifest']+(FULL if a.detail=='full' else [])
 for t in tables:write(out[t],t,Path(a.outdir)/t/f'{a.batch_id}.parquet',a.format)
 print(f'parser={V} batch={a.batch_id} detail={a.detail} samples={len(out["manifest"])} ok={sum(x["status"]=="OK" for x in out["manifest"])} warn={sum(x["status"]=="WARN" for x in out["manifest"])} error={sum(x["status"]=="ERROR" for x in out["manifest"])}')

def rd(d,cols=None):
 fs=glob.glob(os.path.join(d,'*.parquet'));return pa.concat_tables([pq.read_table(f,columns=cols) for f in fs]).to_pandas()
def matrix(a):
    """Vectorised matrix/summary/reference step - scales to 200K+ samples."""
    import pandas as pd
    col = 'phenotype_harmonised' if a.value == 'harmonised' else 'phenotype'
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    g = rd(a.gene_calls, ['sample_id', 'guideline_source', 'gene', col, 'phenotype_status'])
    m = rd(a.manifest)
    ap = rd(a.apoe, ['sample_id', 'apoe_status'])

    # gene coverage (before any filtering)
    cov = (g.groupby(['guideline_source', 'gene', 'phenotype_status']).sample_id
             .nunique().unstack(fill_value=0).reset_index())
    cov.insert(2, 'samples_total', m.sample_id.nunique())
    cov.to_csv(out / 'gene_coverage.csv', index=False)

    # wide matrix: one value if sources agree, else SRC:value | SRC:value
    g = g.dropna(subset=['sample_id', 'gene', col])
    if a.called_only:
        g = g[g.phenotype_status == 'CALLED']
    g = (g.drop_duplicates(['sample_id', 'gene', 'guideline_source', col])
          .sort_values(['sample_id', 'gene', 'guideline_source'], kind='stable'))
    n = g.groupby(['sample_id', 'gene'])[col].transform('nunique')
    g['cell'] = g[col].where(n == 1, g['guideline_source'] + ':' + g[col])
    g = g.drop_duplicates(['sample_id', 'gene', 'cell'])
    w = g.groupby(['sample_id', 'gene'], sort=False)['cell'].agg(' | '.join).unstack('gene')
    del g

    w = w.reindex(sorted(set(m.sample_id) | set(w.index)))
    w['APOE'] = w.index.map(dict(zip(ap.sample_id, ap.apoe_status))).fillna('Not Found')
    w = w[['APOE'] + sorted(c for c in w.columns if c != 'APOE')]
    w.index.name = 'sample_id'
    w.reset_index().to_parquet(out / 'sample_gene_matrix.parquet', index=False)
    w.to_csv(out / 'sample_gene_matrix.csv')

    summary = [
        ('parser_version', V),
        ('samples_total', m.sample_id.nunique()),
        ('samples_ok', int((m.status == 'OK').sum())),
        ('samples_warn', int((m.status == 'WARN').sum())),
        ('samples_error', int((m.status == 'ERROR').sum())),
        ('duplicate_sample_ids', int(m.sample_id.duplicated().sum())),
        ('unmapped_fields_total', int(m.n_unmapped_fields.fillna(0).sum())),
    ]
    summary += [(f'apoe_{k}', int(v)) for k, v in ap.apoe_status.value_counts().items()]
    pd.DataFrame(summary, columns=['metric', 'value']).to_csv(out / 'run_summary.csv', index=False)

    # deduplicated reference catalogue -> <outdir>/../reference/
    for d in a.ref_dirs:
        name = Path(d).name
        fs = glob.glob(os.path.join(d, '*.parquet'))
        if name in REF and fs:
            t = pa.concat_tables([pq.read_table(f) for f in fs])
            keep = ~t.select(REF[name]).to_pandas().duplicated()
            r = out.parent / 'reference'
            r.mkdir(exist_ok=True)
            pq.write_table(t.filter(pa.array(keep.values)), r / f'{name}.parquet', compression='zstd')
    print(f'matrix samples={len(w)} genes={len(w.columns)}')

def cli():
    p = argparse.ArgumentParser(description=f'PharmCAT JSON -> Parquet (v{V})')
    sp = p.add_subparsers(dest='cmd')

    q = sp.add_parser('parse')
    q.add_argument('--manifest', required=True)
    q.add_argument('--batch-id', default='b00001')
    q.add_argument('--outdir', default='.')
    q.add_argument('--format', choices=['parquet', 'csv'], default='parquet')
    q.add_argument('--detail', choices=['full', 'core'], default='full')
    q.add_argument('--emit-variants', action='store_true')
    q.add_argument('--include-drug-phenotypes', action='store_true')
    q.add_argument('--fail-on-error', action='store_true')

    m = sp.add_parser('matrix')
    m.add_argument('--gene-calls', required=True)
    m.add_argument('--apoe', required=True)
    m.add_argument('--manifest', required=True)
    m.add_argument('--outdir', default='matrix')
    m.add_argument('--value', choices=['raw', 'harmonised'], default='raw')
    m.add_argument('--ref-dirs', nargs='*', default=[])
    m.add_argument('--called-only', action='store_true')
    m.add_argument('--include-drug-phenotypes', action='store_true')
    return p


if __name__ == '__main__':
    a = cli().parse_args()
    if a.cmd == 'parse':
        parse(a)
    elif a.cmd == 'matrix':
        matrix(a)
    else:
        cli().print_help()
        sys.exit(2)
