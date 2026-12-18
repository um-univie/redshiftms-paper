"""Meaningful controls for target support and omitted competing assignments."""
from pathlib import Path
import json
from curate_target_labels import audit,ROOT

p=ROOT/'tmp/synthetic.mzid'
peptides=['PEPA','PEPB','PEPI','PEPL','PEPD','PEPC']
xml=['<MzIdentML xmlns="http://psidev.info/psi/pi/mzIdentML/1.1"><SequenceCollection>']
for seq in peptides:xml.append(f'<Peptide id="{seq}"><PeptideSequence>{seq}</PeptideSequence></Peptide>')
xml += ['<PeptideEvidence id="target" isDecoy="false"/>','<PeptideEvidence id="decoy" isDecoy="true"/>','</SequenceCollection>']
for scan,entries in [(1,[('PEPA','target'),('PEPB','target')]),(2,[('PEPI','target'),('PEPL','target')]),(3,[('PEPD','decoy')]),(4,[('PEPC','target')])]:
    xml.append(f'<SpectrumIdentificationResult><cvParam name="scan number(s)" value="{scan}"/>')
    for rank,(seq,kind) in enumerate(entries,1):
        xml.append(f'<SpectrumIdentificationItem peptide_ref="{seq}" rank="{rank}"><cvParam name="MS-GF:QValue" value="0.005"/><PeptideEvidenceRef peptideEvidence_ref="{kind}"/></SpectrumIdentificationItem>')
    xml.append('</SpectrumIdentificationResult>')
xml.append('</MzIdentML>');p.write_text(''.join(xml))
prefix='mzspec:USI000000:synthetic:scan:'
labels={(prefix+'1','PEPA'),(prefix+'2','PEPI'),(prefix+'3','PEPD')}
counts,clean=audit(p,labels)
assert clean==[dict(USI=prefix+'2',PeptideSequence='PEPL')]
assert counts['ambiguous_target_scans']==1 and counts['in_annotation_decoy_only']==1
report=dict(status='passed',checks=['Competing target omitted from old CSV excludes scan','I/L-equivalent targets remain one identity','Decoy-only labels removed','No new label added outside archived chosen annotations'])
(ROOT/'target_policy_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(report)
