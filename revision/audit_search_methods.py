"""Recover actual search protocols and sample selections from archived records."""
from pathlib import Path
from collections import Counter
import hashlib, json, re
import xml.etree.ElementTree as ET

ROOT=Path('/scr/kaldra/muhlir/artifacts/redshiftms-methods-20261111')
OLD=Path('/scr/kaldra/muhlir/projects_old/oxidems')


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def protocol(p):
    digest=hashlib.sha256();parts=[];capture=False
    with p.open('rb') as f:
        for line in f:
            digest.update(line)
            if any(x in line for x in [b'<AnalysisSoftwareList>',b'<AnalysisProtocolCollection>',b'<Inputs>']):capture=True
            if capture:parts.append(line)
            if any(x in line for x in [b'</AnalysisSoftwareList>',b'</AnalysisProtocolCollection>']):capture=False
            if b'</Inputs>' in line:break
        else:raise ValueError(f'Incomplete header: {p}')
    raw=b''.join(parts).decode()
    xml=ET.fromstring('<audit>'+raw+'</audit>')
    search=xml.find('.//SpectrumIdentificationProtocol');db=xml.find('.//SearchDatabase')
    result=dict(path=str(p),header_through_inputs_sha256=digest.hexdigest(),
        software=xml.find('.//AnalysisSoftware').attrib,
        parameters={e.attrib['name']:e.attrib.get('value') for e in search.findall('.//AdditionalSearchParams/userParam')},
        modifications=[dict(m.attrib,terms=[e.attrib for e in m]) for m in search.findall('.//SearchModification')],
        enzymes=[dict(e.attrib,terms=[x.attrib for x in e.findall('.//cvParam')]) for e in search.findall('.//Enzyme')],
        tolerance=[e.attrib for e in search.findall('.//ParentTolerance/cvParam')],
        database=dict(db.attrib,terms=[e.attrib for e in db.findall('cvParam')]))
    return result,raw


def main():
    out=ROOT/'search_audit';out.mkdir(exist_ok=False)
    files=[];manifests=[];sources=[]
    for ds in ['PXD023047','PXD021518']:
        files += [(ds,p) for p in sorted((OLD/'oxidems/tests'/ds).glob('*.mzid'))]
        for name in ['Mods.txt','run_msgf.sh','extract_mzid_annotations.py']:
            p=OLD/'oxidems/tests'/ds/name
            if p.exists():sources.append(p)
    for ds in ['PXD000561','PXD000865','PXD004452']:
        p=OLD/'dataset_manifests'/f'{ds}_doe_sample.txt';sources.append(p)
        lines=p.read_text().splitlines()
        found=[]
        for line in lines[:10]:
            target=Path(line.replace('/scratch/muhlir/','/scr/kaldra/muhlir/')).with_suffix('.mzid')
            candidates=[target,Path(str(target).replace('/projects/oxidems/','/projects_old/oxidems/'))]
            for candidate in candidates:
                if candidate.is_file():
                    found.append(candidate);break
            if len(found)==2:break
        files += [(ds,p) for p in found]
        manifests.append(dict(dataset=ds,path=str(p),sha256=sha(p),selected_files=len(lines),representative_mzid_found=len(found)))
    reports=[]
    for ds,p in files:
        result,raw=protocol(p);result['dataset']=ds;reports.append(result)
        (out/(ds+'_'+p.stem+'_header.xml')).write_text(raw)
    for p in [OLD/'dataset_manifests/README.md',OLD/'msgf_full_run/setup_split.py',OLD/'msgf_full_run/jobs/job_00_ds1-01.sbatch',OLD/'oxidems/examples/astral_figures.rs',OLD/'baseline-427eb43/source/examples/astral_figures.rs',OLD/'redshiftms-paper/doe/evaluate_clustering.py']:
        sources.append(p)
    manifest=[dict(path=str(p),sha256=sha(p)) for p in sources]
    fasta=Path('/scr/kaldra/muhlir/data/fasta/UP000005640_9606.fasta')
    if fasta.is_file():manifest.append(dict(path=str(fasta),sha256=sha(fasta),note='Current archived FASTA bytes; release date and identity to every historical search not certified.'))
    (out/'search_protocols.json').write_text(json.dumps(reports,indent=2)+'\n')
    (out/'sample_manifests.json').write_text(json.dumps(manifests,indent=2)+'\n')
    (out/'sources.json').write_text(json.dumps(manifest,indent=2)+'\n')
    summary={ds:dict(files=sum(r['dataset']==ds for r in reports),
        protocols=list({json.dumps({k:r[k] for k in ['software','parameters','modifications','enzymes','tolerance','database']},sort_keys=True) for r in reports if r['dataset']==ds})) for ds in sorted({r['dataset'] for r in reports})}
    (out/'protocol_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('Audited',Counter(r['dataset'] for r in reports),flush=True)
    print('Sample selections',manifests,flush=True)


if __name__=='__main__':main()
