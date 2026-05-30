import pandas as pd
import urllib.request
import urllib.parse
import json
import os

candidate_file = r"C:\Projectbulid\Myopia\CP6_assembly\data\36_expanded_mr_candidates.csv"
output_file = r"C:\Projectbulid\Myopia\CP6_assembly\data\gene_to_ensg.csv"

df = pd.read_csv(candidate_file)
genes = df['gene'].unique().tolist()

url = 'https://mygene.info/v3/query'
data = urllib.parse.urlencode({'q': ','.join(genes), 'scopes': 'symbol', 'fields': 'ensembl.gene', 'species': 'human'}).encode('utf-8')
req = urllib.request.Request(url, data=data)

with urllib.request.urlopen(req) as response:
    result = json.loads(response.read().decode('utf-8'))

mapping = []
for item in result:
    symbol = item.get('query')
    ensg = None
    if 'ensembl' in item:
        ens = item['ensembl']
        if isinstance(ens, list):
            ensg = ens[0].get('gene')
        else:
            ensg = ens.get('gene')
    if symbol and ensg:
        mapping.append({'gene': symbol, 'ensg': ensg})

map_df = pd.DataFrame(mapping).drop_duplicates(subset=['gene'])
map_df.to_csv(output_file, index=False)
print(f"Mapped {len(map_df)} / {len(genes)} genes to Ensembl IDs.")
