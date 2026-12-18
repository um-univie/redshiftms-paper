"""Audit q-filtered label extraction for decoys and multiple peptide assignments."""
from pathlib import Path
from collections import Counter, defaultdict
import csv,json,xml.etree.ElementTree as ET
from audit_search_methods import ROOT, OLD, sha

NS='{http://psidev.info/psi/pi/mzIdentML/1.1}'


def audit(p,labels):
    peptides={};decoys={};counts=Counter();scan_peptides=defaultdict(set)
    for _,e in ET.iterparse(p,events=['end']):
        tag=e.tag.removeprefix(NS)
        if tag=='DBSequence':e.clear()
        elif tag=='Peptide':
            peptides[e.attrib['id']]=e.findtext(NS+'PeptideSequence');e.clear()
        elif tag=='PeptideEvidence':
            decoys[e.attrib['id']]=e.attrib.get('isDecoy')=='true';e.clear()
        elif tag=='SpectrumIdentificationResult':
            terms={x.attrib['name']:x.attrib.get('value') for x in e.findall(NS+'cvParam')}
            scan=terms.get('scan number(s)')
            for item in e.findall(NS+'SpectrumIdentificationItem'):
                values={x.attrib['name']:x.attrib.get('value') for x in item.findall(NS+'cvParam')}
                q=values.get('MS-GF:QValue')
                if q is None or float(q)>.01:continue
                assert scan is not None
                key=(f'mzspec:USI000000:{p.stem}:scan:{int(scan)}',peptides[item.attrib['peptide_ref']])
                flags=[decoys[x.attrib['peptideEvidence_ref']] for x in item.findall(NS+'PeptideEvidenceRef')]
                assert flags
                kind='decoy_only' if all(flags) else ('mixed_target_decoy' if any(flags) else 'target_only')
                counts['q_filtered_psms']+=1;counts[kind]+=1
                if key in labels:counts['in_annotation_'+kind]+=1
                else:counts['q_filtered_not_in_annotation']+=1
                scan_peptides[key[0]].add(key[1].replace('I','L'))
                if int(item.attrib['rank'])>1:counts['rank_gt_one']+=1
            e.clear()
    counts['q_filtered_scans']=len(scan_peptides)
    counts['scans_with_multiple_IL_equivalent_sequences']=sum(len(v)>1 for v in scan_peptides.values())
    return dict(file=p.name,**counts)


def main():
    inputs=json.loads(Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json').read_text())
    reports=[];sources=[]
    for ds in ['PXD023047','PXD021518']:
        ann=OLD/'oxidems/tests'/ds/'overall_spectrum_annotations.csv'
        with ann.open() as f:
            labels={(r['USI'],r['PeptideSequence']) for r in csv.DictReader(f) if float(r['MS-GF:QValue'])<=.01}
        sources.append(dict(path=str(ann),sha256=sha(ann)))
        for r in inputs:
            if r['dataset']!=ds:continue
            p=OLD/'oxidems/tests'/ds/(Path(r['path']).stem+'.mzid')
            result=dict(dataset=ds,**audit(p,labels));reports.append(result)
            print(ds,p.name,result.get('in_annotation_decoy_only',0),'decoy-only labels',flush=True)
    out=ROOT/'search_audit'
    (out/'annotation_target_audit.json').write_text(json.dumps(dict(files=reports,annotation_sources=sources),indent=2)+'\n')
    summaries=[]
    for ds in ['PXD023047','PXD021518']:
        counts=Counter()
        for r in reports:
            if r['dataset']==ds:counts.update({k:v for k,v in r.items() if isinstance(v,int)})
        summaries.append(dict(dataset=ds,**counts))
    (out/'annotation_target_summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    print(summaries,flush=True)


if __name__=='__main__':main()
