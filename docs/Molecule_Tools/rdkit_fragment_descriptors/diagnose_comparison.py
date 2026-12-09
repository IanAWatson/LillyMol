import argparse
import csv
import json
from pathlib import Path
from collections import Counter
import numpy as np
import lillymol
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

p=argparse.ArgumentParser()
p.add_argument('matrix',type=Path)
p.add_argument('--queries',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
p.add_argument('--mode',choices=['adapted','original'],default='adapted')
p.add_argument('--name-map',type=Path)
a=p.parse_args()
with np.load(a.matrix) as archive:
 data={key:archive[key] for key in archive.files}
smarts={}
for line in a.queries.read_text().splitlines():
 if line.strip() and not line.startswith('#'):
  smt,name=line.split(maxsplit=1);smarts[name]=smt
name_map_path=a.name_map or a.queries.with_name('rdkit_name_map.tsv')
aliases={}
if name_map_path.exists():
 with name_map_path.open() as inp:
  aliases={row['LillyMolDescriptor']:row['RDKitDescriptor'] for row in csv.DictReader(inp,delimiter='\t')}
if a.mode == 'original':
 smarts=dict(zip(rdMolDescriptors.GetFragmentDescriptorNames(),rdMolDescriptors.GetFragmentDescriptorSmarts()))
 for name,original in aliases.items():smarts[name]=smarts[original]
 left=data['lillymol_original'];right=data['rdkit_standardized']
else:
 left=data['lillymol'];right=data['rdkit_adapted']
lillymol.set_aromatic_bonds_lose_kekule_identity(1)
cache={}; rows=[]
for row,col in zip(*np.where((left!=right) & (right>=0))):
 name=str(data['names'][col]);smi=str(data['standardized_smiles'][row])
 m=lillymol.MolFromSmiles(smi);m.compute_aromaticity_if_needed();r=Chem.MolFromSmiles(smi)
 result={'record':int(row),'id':str(data['identifiers'][row]),'descriptor':name,'smiles':smi,
         'lm':int(left[row,col]),'rd':int(right[row,col])}
 if m.natoms()!=r.GetNumAtoms():
  result['class']='atom_count';rows.append(result);continue
 ring=list(m.get_ring_membership())
 result['aromaticity']=[i for i in range(m.natoms()) if m.is_aromatic(i)!=r.GetAtomWithIdx(i).GetIsAromatic()]
 result['ring_membership']=[(i,ring[i],r.GetRingInfo().NumAtomRings(i)) for i in range(m.natoms()) if ring[i]!=r.GetRingInfo().NumAtomRings(i)]
 result['formal_charge']=[i for i in range(m.natoms()) if m.formal_charge(i)!=r.GetAtomWithIdx(i).GetFormalCharge()]
 result['hydrogens']=[i for i in range(m.natoms()) if m.hcount(i)!=r.GetAtomWithIdx(i).GetTotalNumHs(includeNeighbors=True)]
 bonds=[]
 for b in m.bonds():
  a1,a2=b.a1(),b.a2();rb=r.GetBondBetweenAtoms(a1,a2)
  lmtype=1.5 if b.is_aromatic() else 3 if b.is_triple_bond() else 2 if b.is_double_bond() else 1
  if rb is None or lmtype!=rb.GetBondTypeAsDouble():bonds.append((a1,a2,lmtype, None if rb is None else rb.GetBondTypeAsDouble()))
 result['bonds']=bonds
 if name not in cache:
  q=lillymol.SubstructureQuery();assert q.build_from_smarts(smarts[name]);q.set_find_unique_embeddings_only(True)
  cache[name]=(q,Chem.MolFromSmarts(smarts[name]))
 q,rq=cache[name]
 lmemb=[list(x) for x in q.substructure_search_embeddings(m)]
 rdemb=[list(x) for x in r.GetSubstructMatches(rq,uniquify=True)]
 result['reparsed_lm_count']=len(lmemb)
 result['reparsed_rd_count']=len(rdemb)
 result['lm_embeddings']=lmemb[:15];result['rd_embeddings']=rdemb[:15]
 if len(rdemb)!=result['rd']:
  result['class']='rdkit_count_roundtrip'
 elif len(lmemb)!=result['lm']:
  result['class']='lillymol_smiles_roundtrip'
 elif result['formal_charge'] or result['hydrogens']:
  result['class']='representation'
 elif result['aromaticity'] or result['bonds']:
  result['class']='aromaticity_or_bond_representation'
 elif result['ring_membership'] and (('R' in smarts[name]) or ('r' in smarts[name])):
  result['class']='ring_perception'
 else:
  result['class']='matching_candidate'
 rows.append(result)
a.out.write_text(json.dumps(rows,indent=2)+'\n')
print(Counter(r['class'] for r in rows))
for r in rows:
 if r['class'] in ['matching_candidate','lillymol_smiles_roundtrip']:
  print(r['id'],r['descriptor'],r['lm'],r['rd'],r['class'],r['smiles'])
