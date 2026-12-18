"""Derive target-supported, unambiguous labels as a subset of archived labels."""
from pathlib import Path
from collections import Counter, defaultdict
import csv,json,xml.etree.ElementTree as ET
from audit_search_methods import ROOT, OLD, sha

NS='{http://psidev.info/psi/pi/mzIdentML/1.1}'


def audit(p,labels):
    peptides={};decoys={};counts=Counter();scan_peptides=defaultdict(set);target_peptides=defaultdict(set)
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
                if key in labels:
                    counts['in_annotation_'+kind]+=1
                else:counts['q_filtered_not_in_annotation']+=1
                if not all(flags):target_peptides[key[0]].add(key[1].replace('I','L'))
                scan_peptides[key[0]].add(key[1].replace('I','L'))
                if int(item.attrib['rank'])>1:counts['rank_gt_one']+=1
            e.clear()
    counts['q_filtered_scans']=len(scan_peptides)
    counts['scans_with_multiple_IL_equivalent_sequences']=sum(len(v)>1 for v in scan_peptides.values())
    allowed={(u,seq.replace('I','L')) for u,seq in labels}
    clean=[dict(USI=k,PeptideSequence=next(iter(v))) for k,v in sorted(target_peptides.items()) if len(v)==1 and (k,next(iter(v))) in allowed]
    counts['target_supported_unambiguous_scans']=len(clean)
    counts['ambiguous_target_scans']=sum(len(v)>1 for v in target_peptides.values())
    return dict(file=p.name,**counts),clean


def main():
    inputs=json.loads(Path('/scr/kaldra/muhlir/artifacts/redshiftms-revision-20261109/audit_input_manifest.json').read_text())
    reports=[];sources=[]
    out=ROOT/'target_labels_v2';out.mkdir(exist_ok=False)
    (out/'policy.json').write_text(json.dumps(dict(qvalue_max=.01,source='Subset of archived annotations with at least one target protein in the mzIdentML peptide evidence',identity='Peptide sequence with I/L equivalence; modifications not distinguished',ambiguity='Drop scans with competing I/L-distinct target sequences among ALL q-filtered mzIdentML PSMs, including alternatives omitted from the archived annotation CSV',rank='No new rank filter; ambiguous passing target sequences are excluded',purpose='Annotation correction without retuning or rerunning clustering'),indent=2)+'\n')
    for ds in ['PXD023047','PXD021518']:
        ann=OLD/'oxidems/tests'/ds/'overall_spectrum_annotations.csv'
        with ann.open() as f:
            labels={(r['USI'],r['PeptideSequence']) for r in csv.DictReader(f) if float(r['MS-GF:QValue'])<=.01}
        sources.append(dict(path=str(ann),sha256=sha(ann)))
        clean=[]
        for r in inputs:
            if r['dataset']!=ds:continue
            p=OLD/'oxidems/tests'/ds/(Path(r['path']).stem+'.mzid')
            result,selected=audit(p,labels);result=dict(dataset=ds,**result);reports.append(result);clean.extend(selected)
            print(ds,p.name,result.get('in_annotation_decoy_only',0),'decoy-only labels',flush=True)
        assert len(clean)==len({r['USI'] for r in clean})
        with (out/(ds+'.csv')).open('w') as f:
            w=csv.DictWriter(f,fieldnames=['USI','PeptideSequence'],lineterminator='\n');w.writeheader();w.writerows(clean)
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
