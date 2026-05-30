import urllib.request
import re

url = "https://gtexportal.org/home/downloads/adult-gtex/qtl"
req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
try:
    html = urllib.request.urlopen(req).read().decode('utf-8')
    links = re.findall(r'https://[^"]+\.v8\.signif_variant_gene_pairs\.txt\.gz', html)
    print("Found direct signif links:", len(links))
    print(links[:5])
    
    links_all = re.findall(r'https://[^"]+gtex[^"]+', html)
    print("Sample links found:", links_all[:10])
except Exception as e:
    print("Error:", e)
