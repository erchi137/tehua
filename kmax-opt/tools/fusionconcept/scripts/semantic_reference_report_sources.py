"""Discover public technical reports cited by already-evaluated related models.

Resolvers are optional: a known citation is a lead, not an applicability
decision. Content and page-indexed extraction are preserved for later mapping.
"""
import datetime
import hashlib
import io
import json
import re
import tomllib
import urllib.parse
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

from pypdf import PdfReader


def related_sources(gap):
    path=Path((gap.get('lineage') or {}).get('parent_result') or '')
    if not path.is_file():
        return {'status':'parent_evaluation_unavailable','sources':[]}
    try:
        raw=path.read_bytes();report=tomllib.loads(raw.decode('utf8'))
        ref=report.get('semantic_reference',{});category=gap.get('process_category')
        sources={}
        for group in ('selected_models','computed_models'):
            for item in ref.get(group,{}).values():
                if not isinstance(item,dict) or item.get('category')!=category:
                    continue
                source=item.get('source')
                if not isinstance(source,str) or not source.strip():continue
                entry=sources.setdefault(source,{'source':source,'assumptions':item.get('assumptions',[])})
                entry.setdefault('models',[]).append(item.get('formula',item.get('category')))
        return {'status':'inspected','parent_result':str(path.resolve()),
                'parent_result_sha256':hashlib.sha256(raw).hexdigest(),'sources':list(sources.values())}
    except (OSError,ValueError,TypeError,KeyError) as exc:
        return {'status':'parent_evaluation_unreadable','reason':str(exc),'sources':[]}


def identifiers(sources):
    found=[]
    for item in sources:
        for match in re.findall(r'\b[A-Z]{2,8}-[A-Z]{2,12}-[A-Z0-9]+(?:[./-][A-Z0-9]+)+\b',item['source']):
            if match not in found:found.append(match)
    return found


def osti_identifier(identifier):
    endpoint='https://www.osti.gov/api/v1/records?'+urllib.parse.urlencode(
        {'identifier':'"'+identifier+'"','rows':10})
    request=urllib.request.Request(endpoint,headers={'User-Agent':'FusionConceptResearch/1.0','Accept':'application/json'})
    with urllib.request.urlopen(request,timeout=20) as response:items=json.load(response)
    matches=[]
    for item in items:
        if identifier.upper() not in str(item.get('report_number','')).upper():continue
        matches.append({'title':item.get('title'),'report_number':item.get('report_number'),
                        'published':item.get('publication_date'),'osti_id':item.get('osti_id'),
                        'links':item.get('links',[])})
    return {'provider':'osti_identifier','request':endpoint,'identifier':identifier,
            'status':'completed','hits':matches}


class _PdfLinks(HTMLParser):
    def __init__(self):super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag.lower()!='a':return
        href=dict(attrs).get('href','')
        if '.pdf' in urllib.parse.urlsplit(href).path.lower():self.links.append(href)


class _CitationPdf(HTMLParser):
    def __init__(self):super().__init__();self.urls=[]
    def handle_starttag(self,tag,attrs):
        if tag.lower()!='meta':return
        item=dict(attrs)
        if item.get('name','').lower()=='citation_pdf_url' and item.get('content'):
            self.urls.append(item['content'])


def doe_handbook(identifier, evidence_dir):
    """Resolve DOE handbook identifiers through DOE's public standard pages."""
    if not re.fullmatch(r'DOE-HDBK-[A-Z0-9./-]+',identifier):
        raise ValueError('identifier is not a DOE handbook')
    slug=identifier.lower().replace('/','')
    landing='https://www.energy.gov/ehss/articles/'+slug
    request=urllib.request.Request(landing,headers={'User-Agent':'FusionConceptResearch/1.0'})
    with urllib.request.urlopen(request,timeout=20) as response: html=response.read().decode('utf8',errors='replace')
    parser=_PdfLinks();parser.feed(html)
    links=list(dict.fromkeys(urllib.parse.urljoin(landing,x) for x in parser.links))
    if len(links)!=1:raise ValueError(f'official landing page has {len(links)} PDF links; cannot select uniquely')
    pdf_url=links[0];dest=Path(evidence_dir)/('report_'+hashlib.sha256(identifier.encode()).hexdigest()[:20])
    dest.mkdir(parents=True,exist_ok=True)
    pdf=dest/'source.pdf';extracted=dest/'pages.json';meta=dest/'content.json'
    if pdf.is_file() and extracted.is_file() and meta.is_file():
        info=json.loads(meta.read_text(encoding='utf8'))
        if hashlib.sha256(pdf.read_bytes()).hexdigest()!=info['content_sha256']:
            raise ValueError('cached report content differs from its record')
        return {**info,'cache_reused':True}
    request=urllib.request.Request(pdf_url,headers={'User-Agent':'FusionConceptResearch/1.0'})
    with urllib.request.urlopen(request,timeout=30) as response:raw=response.read()
    reader=PdfReader(io.BytesIO(raw));pages=[{'page_index':i,'text':page.extract_text() or ''}
                                             for i,page in enumerate(reader.pages)]
    joined=' '.join(p['text'] for p in pages)
    if identifier.lower() not in joined.lower():raise ValueError('downloaded PDF does not contain the referenced identifier')
    pdf.write_bytes(raw)
    extracted.write_text(json.dumps({'schema':'pdf_page_text_v1','pages':pages},ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    info={'adapter':'doe_handbook_pdf_v1','status':'content_available_unmapped','identifier':identifier,
          'source_url':pdf_url,'landing_url':landing,'accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
          'content_sha256':hashlib.sha256(raw).hexdigest(),'fulltext_path':str(pdf.resolve()),
          'pages_path':str(extracted.resolve()),'pages_sha256':hashlib.sha256(extracted.read_bytes()).hexdigest(),
          'page_count':len(pages),'cache_reused':False}
    meta.write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    return info


def open_pdf(hit, evidence_dir):
    """Fetch an explicitly linked open PDF with page-indexed text evidence."""
    url=hit.get('open_access_url')
    if not isinstance(url,str):raise ValueError('open-access PDF link is missing')
    path=urllib.parse.urlsplit(url).path.lower()
    landing=None
    fetched=None;content_type=''
    if not (path.endswith('.pdf') or '/pdf/' in path):
        request=urllib.request.Request(url,headers={'User-Agent':'FusionConceptResearch/1.0'})
        with urllib.request.urlopen(request,timeout=20) as response:
            fetched=response.read();content_type=response.headers.get('Content-Type','')
        if not fetched.startswith(b'%PDF-'):
            landing=url
            parser=_CitationPdf();parser.feed(fetched.decode('utf8',errors='replace'))
            links=list(dict.fromkeys(urllib.parse.urljoin(url,x) for x in parser.urls))
            if len(links)!=1:raise ValueError('open-access page does not identify one citation PDF')
            url=links[0];fetched=None
    dest=Path(evidence_dir)/('open_pdf_'+hashlib.sha256(url.encode()).hexdigest()[:20])
    dest.mkdir(parents=True,exist_ok=True)
    pdf=dest/'source.pdf';pages_file=dest/'pages.json';meta=dest/'content.json'
    if pdf.is_file() and pages_file.is_file() and meta.is_file():
        info=json.loads(meta.read_text(encoding='utf8'))
        if hashlib.sha256(pdf.read_bytes()).hexdigest()!=info['content_sha256']:
            raise ValueError('cached PDF differs from its record')
        return {**info,'cache_reused':True}
    if fetched is None:
        request=urllib.request.Request(url,headers={'User-Agent':'FusionConceptResearch/1.0'})
        with urllib.request.urlopen(request,timeout=30) as response:
            raw=response.read();content_type=response.headers.get('Content-Type','')
    else:
        raw=fetched
    if not raw.startswith(b'%PDF-'):raise ValueError('open-access link did not return a PDF')
    reader=PdfReader(io.BytesIO(raw));pages=[{'page_index':i,'text':page.extract_text() or ''}
                                             for i,page in enumerate(reader.pages)]
    pdf.write_bytes(raw)
    pages_file.write_text(json.dumps({'schema':'pdf_page_text_v1','pages':pages},ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    info={'adapter':'open_pdf_v1','status':'content_available_unmapped','source_url':url,
          'title':hit.get('title'),'doi':hit.get('doi'),'published':hit.get('published'),
          'accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
          'content_type':content_type,'content_sha256':hashlib.sha256(raw).hexdigest(),
          'fulltext_path':str(pdf.resolve()),'pages_path':str(pages_file.resolve()),
          'pages_sha256':hashlib.sha256(pages_file.read_bytes()).hexdigest(),
          'page_count':len(pages),'cache_reused':False}
    if landing:info['landing_url']=landing
    meta.write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    return info
