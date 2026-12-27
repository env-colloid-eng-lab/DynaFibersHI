"""Package the Japanese report, graphs and comparison CSVs in one offline HTML file."""
import argparse
import base64
import html
from pathlib import Path
import re
import subprocess

STYLE="""
*{box-sizing:border-box}
:root{--ink:#152f46;--slate:#466178;--accent:#006c77;--line:#d4e2ec}
body{font-family:system-ui,'Noto Sans CJK JP','Hiragino Kaku Gothic ProN','Meiryo',sans-serif;
     margin:0;color:var(--ink);font-size:17px;line-height:1.85;line-break:strict}
main{max-width:1200px;margin:auto;padding:2.2rem 5% 6rem}
header{letter-spacing:.11em;color:var(--accent);font-size:.85rem;font-weight:700}
nav{position:sticky;top:0;z-index:1;background:white;border-top:1px solid var(--line);
    border-bottom:1px solid var(--line);display:flex;gap:1.2rem;padding:.6rem 0;
    overflow:auto;white-space:nowrap;line-height:1.6}
nav a{text-decoration:none;font-size:.94rem;font-weight:650}
h1{font-size:clamp(1.7rem,3vw,2.4rem);line-height:1.48;margin:.4rem 0 1.4rem}
h2{font-size:clamp(1.35rem,2vw,1.7rem);line-height:1.5;padding-top:.8rem;
   border-top:3px solid var(--ink);margin-top:3.7rem;scroll-margin-top:3.7rem}
h3{font-size:1.2rem;line-height:1.6;color:var(--accent);margin-top:2.5rem}
a{color:var(--accent);text-underline-offset:.18em}
p,li{max-width:54em} strong{font-weight:700}
img{width:100%;height:auto;display:block;border:1px solid var(--line);margin:1.6rem 0 0}
figure{margin:1.6rem 0}figcaption{font-size:.85rem;color:var(--slate);padding:.4rem 0}
figure img{margin:0}
table{font-variant-numeric:tabular-nums;border-collapse:collapse;display:block;overflow:auto;
      white-space:nowrap;font-size:.93rem;margin:1.4rem 0}
th,td{padding:.45rem 1.1rem;border-bottom:1px solid var(--line);text-align:right}
th:first-child,td:first-child{text-align:left}th{background:#e6f2f4}
code{font-size:.92em;background:#eef4f7;padding:.08em .26em;overflow-wrap:anywhere}
details{margin:1rem 0}summary{cursor:pointer;color:var(--accent);font-weight:bold}
@media(max-width:650px){body{font-size:16px}main{padding:1.8rem 4%}nav{gap:.95rem}td,th{padding:.35rem .65rem}}
@media print{nav,header{display:none}table{font-size:10pt}figure,table{break-inside:avoid}h2,h3{break-after:avoid}main{padding:0}}
"""


def publish(folder,target):
    text=(folder/'report.md').read_text()
    body=subprocess.check_output(['pandoc','--from=gfm+implicit_figures','--to=html5',
                                  '--wrap=none'],input=text,text=True)
    def embed(match):
        tag,kind,name=match.groups()
        file=folder/name
        data=base64.b64encode(file.read_bytes()).decode('ascii')
        mime={'png':'image/png','csv':'text/csv;charset=utf-8'}[file.suffix[1:]]
        extra=f'download="{file.name}" ' if kind=='href' else ''
        return f'<{tag} {extra}{kind}="data:{mime};base64,{data}"'
    body=re.sub(r'<(img|a) (src|href)="([a-zA-Z0-9_./-]+\.(?:png|csv))"',embed,body)
    if 'src="fig' in body or '.csv">' in body:
        raise ValueError('Unbundled resource')
    title=html.escape(text.splitlines()[0].lstrip('# '))
    links=['Fig. 2(c)','Fig. 1(a)','Fig. 2(e)','頻度と間隔','検証条件','解釈と次の検証']
    nav='<nav>'+''.join(f'<a href="#part{i}">{t}</a>' for i,t in enumerate(links))+'</nav>'
    ids=iter(range(len(links)))
    if len(re.findall('<h2[ >]',body))!=len(links):
        raise ValueError('Section count')
    body=re.sub('<h2[^>]*>',lambda m:f'<h2 id="part{next(ids)}">',body)
    body=body.replace('</h1>','</h1>'+nav,1)
    with target.open('x') as f:
        f.write(f'''<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title><style>{STYLE}</style></head>
<body><main><header>CUNHA ET AL. &nbsp; / &nbsp; 2026 &nbsp; · &nbsp; 数値再現試験</header>
{body}</main></body></html>''')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('target',type=Path)
    args=p.parse_args()
    publish(args.folder,args.target)
