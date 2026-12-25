import csv,collections
r=list(csv.DictReader(open('../visium_prospective/ref/data_Hest_Bench_HEST_v1_1_0.csv',encoding='utf-8-sig')))
h=[x for x in r if x['species']=='Homo sapiens']
T=collections.defaultdict(list)
for x in h: T[x['dataset_title']].append(x)
print(len(h), len(T))
for t,v in sorted(T.items()):
    a=v[0]
    techs='/'.join(sorted({x['st_technology'] for x in v}))
    orgs='/'.join(sorted({x['organ'] for x in v}))
    pats=sorted({x['patient'] for x in v if x['patient']})
    print(len(v), '|', t[:60], '|', techs, '|', orgs, '|', len(pats), pats[:3], 'miss', sum(not x['patient'] for x in v), '|', a['id'], '|', '10x' if '10xgenomics' in a['download_page_link1']+a['study_link'] else (a['study_link'] or a['download_page_link1'])[8:55], '|', '/'.join(sorted({x['preservation_method'] for x in v})))
