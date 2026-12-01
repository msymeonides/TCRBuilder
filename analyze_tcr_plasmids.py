#!/usr/bin/env python3
"""Analyze TCR whole-plasmid sequencing; see README_TCR_analysis.md.
Dependencies: pip install biopython (Python standard library handles XLSX and CSV).
"""
from __future__ import annotations
import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
import csv
import re
import statistics
import sys
import zipfile
from collections import defaultdict, Counter
from pathlib import Path
from xml.etree import ElementTree as ET

from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

# ====================== USER CONFIGURATION =============================
PURE_MEAN_THRESHOLD = 98.0       # strictly >98% is pure, as specified for this workflow
BACKBONE_WINDOW_BP = 500
BACKBONE_MIN_MEDIAN_CONSENSUS = 99.0  # flag windows STRICTLY below 99%
NEIGHBOR_MINOR_ALLELE_THRESHOLD = 5.0  # percent at discriminating positions
NEIGHBOR_MIN_INFORMATIVE_SITES = 12
NEIGHBOR_MIN_SUPPORTING_FRACTION = 0.50
REQUIRED_IDENTITY_PERCENT = 100.0 # strict nucleotide identity
MIN_EXPECTED_COVERAGE = 100.0   # require full-length intended eBlock
# The ONLY exception: TCRb eBlock junction, 5th base from 3' end, G -> A.
ALLOW_TCRB_JUNCTION_G_TO_A = True
ALLOW_SYNONYMOUS_SUBSTITUTIONS = True
TRANSLATION_START_MOTIF = "GGGGATCGCTCGAGACCATG"  # ATG is the last 3 bases
# Diagnostics, NOT permission to classify an incorrect sequence as usable.
DIAGNOSTIC_MIN_IDENTITY = 95.0
DIAGNOSTIC_KMER_SIZE = 15
DIAGNOSTIC_TOP_CANDIDATES = 8
# Explicitly failed sequencing is treated as no plasmid, per user assumption.
FAIL_MEANS_NO_PLASMID = True
# Each sequencing run reads PLATEID_layouts.xlsx from its own dataset folder.
# Local alignment penalties: prefer a nearly complete matching eBlock.
ALIGN_MATCH, ALIGN_MISMATCH, ALIGN_GAP_OPEN, ALIGN_GAP_EXTEND = 2, -3, -6, -1
# =========================================================================

NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
      'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
RELOCATIONS = {
    'D1':'A9','D2':'A10','D3':'B9','D4':'C9','D5':'C10','D6':'C11',
    'H1':'E9','H2':'E10','H3':'F9','H4':'G9','H5':'G10','H6':'G11'
}
COLONY_FIELDS = ['data_folder','plate','sample_number','sample_name','colony','assembly_well',
 'idt_well','insert_name','sequencing_status','sequencing_size','fasta_file','per_base_file','status','reason',
 'mean_consensus_pct','minimum_consensus_pct',
 'bases_below_98pct','bases_below_90pct','region_start_1based','region_end_1based',
 'expected_length_bp','aligned_expected_bp','coverage_pct','identity_pct',
 'matches','mismatches','insertions_bp','deletions_bp','strand',
 'best_other_insert','best_other_identity_pct','best_other_coverage_pct','allowed_junction_variant','synonymous_mismatches','synonymous_changes']
INSERT_FIELDS = ['data_folder','chain','idt_well','assembly_well','insert_name',
 'status','preferred_sample','preferred_colony','preferred_mean_consensus_pct',
 'preferred_identity_pct','colonies_on_layout','colonies_with_files',
 'verified_colonies','purify_colonies','other_or_failed_colonies','sequencing_failed_colonies','notes']


def xlsx_rows(path):
    """Read simple workbook sheets without Excel-specific third-party dependencies."""
    with zipfile.ZipFile(path) as z:
        strings = []
        if 'xl/sharedStrings.xml' in z.namelist():
            root = ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings = [''.join(t.text or '' for t in si.iter('{%s}t' % NS['m']))
                       for si in root]
        sheets = sorted((p for p in z.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+\.xml', p)),
                        key=lambda s: int(re.search(r'sheet(\d+)',s).group(1)))
        for path_in_zip in sheets:
            root = ET.fromstring(z.read(path_in_zip))
            rows = []
            for row in root.findall('.//m:sheetData/m:row', NS):
                cells = {}
                for c in row.findall('m:c', NS):
                    column = re.match(r'[A-Z]+',c.attrib['r']).group()
                    idx = 0
                    for letter in column:idx = idx * 26 + ord(letter) - 64
                    v = c.find('m:v',NS)
                    if c.attrib.get('t') == 'inlineStr':
                        is_el = c.find('m:is',NS)
                        value = ''.join(t.text or '' for t in is_el.iter('{%s}t' % NS['m'])) if is_el is not None else ''
                    elif v is None: value = ''
                    elif c.attrib.get('t') == 's':value = strings[int(v.text)]
                    else:value = v.text or ''
                    cells[idx-1] = value
                if cells:
                    output = [''] * (max(cells)+1)
                    for idx,value in cells.items():output[idx] = value
                    rows.append(output)
            yield rows


def named_xlsx_sheets(path):
    """Extract sheet *names* and cells; supports shared strings and inline strings.

    The spreadsheet's visible worksheet names, rather than sheet1.xml order,
    define the five required plate maps.
    """
    with zipfile.ZipFile(path) as archive:
        workbook=ET.fromstring(archive.read('xl/workbook.xml'))
        relationships=ET.fromstring(archive.read('xl/_rels/workbook.xml.rels'))
        targets={r.attrib['Id']:r.attrib['Target'].lstrip('/') for r in relationships}
        sheets=[]
        for node in workbook.findall('.//m:sheets/m:sheet',NS):
            relid=node.attrib.get('{%s}id'%NS['r'])
            target=targets.get(relid,'')
            if not target.startswith('xl/'):target='xl/'+target
            sheets.append((node.attrib['name'],target))
        shared=[]
        if 'xl/sharedStrings.xml' in archive.namelist():
            strings=ET.fromstring(archive.read('xl/sharedStrings.xml'))
            shared=[''.join(n.text or '' for n in si.iter('{%s}t'%NS['m'])) for si in strings]
        result={}
        for sheet_name,target in sheets:
            page=ET.fromstring(archive.read(target))
            cells={}
            for c in page.findall('.//m:sheetData/m:row/m:c',NS):
                ref=c.attrib['r'];v=c.find('m:v',NS)
                raw=v.text if v is not None else ''
                if c.attrib.get('t')=='s' and raw:raw=shared[int(raw)]
                elif c.attrib.get('t')=='inlineStr':
                    inline=c.find('m:is',NS)
                    raw=''.join(n.text or '' for n in inline.iter('{%s}t'%NS['m'])) if inline is not None else ''
                cells[ref]=str(raw or '').strip()
            result[sheet_name]=cells
    return result


def workbook_plate_map(cells, sheet_name):
    """Accept standard A-H by 1-12 grid OR well/sample_name two-column table."""
    if not any(value.strip() and value.upper() not in ('BLANK','EMPTY','-') for value in cells.values()):
        return {}
    valid=lambda v: bool(re.fullmatch(r'[A-H](?:[1-9]|1[0-2])',v))
    rows=defaultdict(dict)
    for addr,value in cells.items():
        match=re.fullmatch(r'([A-Z]+)(\d+)',addr)
        if match:rows[int(match.group(2))][match.group(1)]=value
    for rownum,columns in sorted(rows.items()):
        labels={col:val.strip().lower().replace(' ','_') for col,val in columns.items()}
        wells=[col for col,label in labels.items() if label in ('well','position','plate_well')]
        names=[col for col,label in labels.items() if label in ('sample_name','sample','colony','name','insert')]
        if wells and names:
            out={}
            for idx in range(rownum+1,max(rows)+1):
                well=rows[idx].get(wells[0],'').upper();sample=rows[idx].get(names[0],'').upper()
                if not well and not sample:continue
                if not valid(well):raise ValueError(f'{sheet_name}: invalid well {well!r}, row {idx}')
                if well in out:raise ValueError(f'{sheet_name}: duplicate well {well}')
                if sample and sample not in ('BLANK','EMPTY','-'):out[well]=sample
            return out
    as_matrix={}
    for row in range(2,15):
        if cells.get(f'A{row}','').upper()!='A':continue
        if not all(cells.get(f'A{row+i}','').upper()==chr(65+i) for i in range(8)):
            continue
        if not all(cells.get(f'{chr(66+c)}{row-1}','') in ('',str(c+1)) for c in range(12)):
            continue
        for i in range(8):
            label=chr(65+i)
            for col in range(1,13):
                value=cells.get(f'{chr(65+col)}{row+i}','').upper()
                if value and value not in ('BLANK','EMPTY','-'):
                    as_matrix[f'{label}{col}']=value
        return as_matrix
    # A1-L8 grid without row/column labels.
    if not as_matrix and any(cells.get(f'{chr(65+i)}1','') for i in range(12)):
        for i in range(8):
            for col in range(1,13):
                value=cells.get(f'{chr(64+col)}{i+1}','').upper()
                if value and value not in ('BLANK','EMPTY','-'):
                    as_matrix[f'{chr(65+i)}{col}']=value
        if as_matrix and not valid(next(iter(as_matrix.values()))):
            return as_matrix
    raise ValueError(f'{sheet_name}: expected a 96-well grid or well/sample_name table')


def read_run_workbook(path):
    book=named_xlsx_sheets(path)
    required=('IDT-eBlocks','Miniprep Plate','Sequencing Plate','Patches','Glycerols')
    missing=[name for name in required if name not in book]
    if missing:raise ValueError(f'{path.name}: missing required tabs: {", ".join(missing)}')
    maps={name:workbook_plate_map(book[name],name)
          for name in ('Miniprep Plate','Sequencing Plate')}
    maps['Patches']=read_colony_list(book['Patches'],'Patches')
    maps['Glycerols']=read_colony_list(book['Glycerols'],'Glycerols')
    maps['IDT-eBlocks']=book['IDT-eBlocks']
    return maps


def read_colony_list(cells,sheet_name):
    """A1 header Colony; A2 onward exact IDs, without physical well positions."""
    if cells.get('A1','').strip().lower()!='colony':
        raise ValueError(f'{sheet_name}: A1 must contain the header Colony')
    unexpected=[address for address,value in cells.items()
                if re.fullmatch(r'[B-Z]+\d+',address) and value.strip()]
    if unexpected:
        raise ValueError(f'{sheet_name}: only column A is allowed (found {unexpected[:4]})')
    names=set()
    for address,value in cells.items():
        if not re.fullmatch(r'A\d+',address) or address=='A1':continue
        name=value.strip().upper()
        if name in ('','BLANK','EMPTY','-'):continue
        if not re.fullmatch(r'[A-H](?:[1-9]|1[0-2])C\d+(?:C\d+)?',name):
            raise ValueError(f'{sheet_name}: invalid colony identifier {value!r} in {address}')
        if name in names:raise ValueError(f'{sheet_name}: duplicate colony {name}')
        names.add(name)
    return names


def references_from_run_workbook(idt_cells, fallback=None):
    """IDT tab may embed well/name/sequence or show well/name plate layout.

    Only use a separate IDT-eBlocks_v4.xlsx if sequence strings are absent.
    """
    rows=defaultdict(dict)
    for address,value in idt_cells.items():
        m=re.fullmatch(r'([A-Z]+)(\d+)',address)
        if m:rows[int(m.group(2))][m.group(1)]=value
    embedded={}
    for row in rows.values():
        values=[row.get(k,'') for k in ('A','B','C')]
        if re.fullmatch(r'[A-H](?:[1-9]|1[0-2])',values[0].upper()) and re.fullmatch('[ACGTacgt]+',re.sub(r'\s+','',values[2])):
            embedded[values[0].upper()]=(values[1],re.sub(r'\s+','',values[2]).upper())
    if embedded:
        return embedded
    if fallback is None:raise ValueError('IDT-eBlocks tab must contain DNA sequences (well,name,sequence), or supply IDT-eBlocks_v4.xlsx in the dataset folder')
    map_ids=workbook_plate_map(idt_cells,'IDT-eBlocks')
    for well,name in map_ids.items():
        if well not in fallback or fallback[well][0].upper()!=name.upper():
            raise ValueError(f'IDT-eBlocks {well}: {name} differs from reference workbook')
    return {well:fallback[well] for well in map_ids}


def load_eblocks(layout_dir):
    idt_file = layout_dir/'IDT-eBlocks_v4.xlsx'
    if not idt_file.exists():
        raise FileNotFoundError(f'Missing required eBlock reference workbook: {idt_file}')
    eblocks = {}
    for sheet in xlsx_rows(idt_file):
        for r in sheet[1:]:
            if len(r)>=3 and re.fullmatch(r'[A-H](?:[1-9]|1[0-2])',r[0].strip().upper()) and r[2].strip():
                well, name, seq = r[:3]
                seq = re.sub(r'\s+','',seq).upper()
                if not re.fullmatch('[ACGT]+',seq): raise ValueError('Invalid eBlock DNA: '+name)
                eblocks[well.strip().upper()] = (name.strip(),seq)
    if len(eblocks)!=60:print(f'WARNING: expected 60 IDT sequences, found {len(eblocks)}',file=sys.stderr)
    return eblocks


INSERT_NAME_PATTERN=re.compile(r'^(?P<subject>\d+)-(?P<a4b7>pos|neg)-TCR(?P<number>\d+)(?P<chain>A|B)$',re.I)


def parse_insert_identity(name):
    match=INSERT_NAME_PATTERN.fullmatch(name.strip())
    if not match:raise ValueError(f'Invalid TCR eBlock name {name!r}; expected 4009-neg-TCR2A')
    subject=match['subject'];a4b7=match['a4b7'].lower()
    tcr_number=int(match['number']);chain='TCRa' if match['chain'].upper()=='A' else 'TCRb'
    return dict(SUBJECT=subject,A4B7=a4b7,TCR_NUMBER=tcr_number,
                PAIR_ID=f'{subject}-{a4b7}-TCR{tcr_number}',CHAIN=chain)


def validate_pair_references(eblocks):
    found=defaultdict(dict)
    for well,(name,_) in eblocks.items():
        info=parse_insert_identity(name)
        expected_chain='TCRa' if well[0] in 'ABCD' else 'TCRb'
        if info['CHAIN']!=expected_chain:
            raise ValueError(f'{well}: {name} chain conflicts with IDT reference plate position')
        if info['CHAIN'] in found[info['PAIR_ID']]:
            raise ValueError(f'Duplicate {info["CHAIN"]} eBlock for {info["PAIR_ID"]}')
        found[info['PAIR_ID']][info['CHAIN']]=(well,name)
    missing={pair:group for pair,group in found.items() if len(group)!=2}
    if missing:
        print(f'  WARNING: {len(missing)} reference TCR pairs lack an alpha or beta insert',file=sys.stderr)
    else:
        print(f'  Reference pairs validated: {len(found)} alpha/beta pairs',flush=True)
    return found


def read_mixed_plate_layout(path, eblocks):
    """Read any sequencing plate as well,sample_name CSV (physical A1-H12).

    Source identifiers are assembly/eBlock plate well + first colony + optional
    restreak colony, e.g. B1C1C3. Relocated assembly wells (D2, H4, etc.)
    are mapped back to their source IDT well before sequence comparison.
    """
    with path.open(newline='', encoding='utf-8-sig') as handle:
        reader=csv.DictReader(handle)
        if list(reader.fieldnames or [])!=['well','sample_name']:
            raise ValueError(f'{path}: expected exactly two columns: well,sample_name')
        found=[]; seen=set(); names=set()
        for line in reader:
            physical=(line.get('well') or '').strip().upper()
            name=(line.get('sample_name') or '').strip().upper()
            if not re.fullmatch(r'[A-H](?:[1-9]|1[0-2])',physical):
                raise ValueError(f'{path}: invalid sequencing well {physical!r}')
            if physical in seen:raise ValueError(f'{path}: duplicate sequencing well {physical}')
            seen.add(physical)
            if not name or name=='BLANK':continue
            if name in names and name!='UNKNOWN':raise ValueError(f'{path}: duplicate sample identifier {name}')
            names.add(name)
            num='ABCDEFGH'.index(physical[0])*12+int(physical[1:])
            m=re.fullmatch(r'([A-H](?:[1-9]|1[0-2]))C(\d+)(?:C(\d+))?',name)
            if name=='UNKNOWN':
                found.append(dict(plate='mixed',chain='unknown',sample_number=num,
                    sequencing_well=physical,sample_name=name,colony='',restreak_colony='',
                    assembly_well='',idt_well='',insert_name='',expected_seq='',untraced=True))
                continue
            if not m:raise ValueError(f'{path}: invalid sample {name!r} in {physical}')
            source_well, colony, restreak=m.groups()
            original=RELOCATIONS.get(source_well,source_well)
            if original not in eblocks:
                raise ValueError(f'{path}: sample {name} refers to absent IDT well {original}')
            insert_name,ref=eblocks[original]
            chain='TCRa' if original[0] in 'ABCD' else 'TCRb'
            found.append(dict(plate='mixed',chain=chain,sample_number=num,
                sequencing_well=physical,sample_name=name,colony=int(colony),
                restreak_colony=int(restreak) if restreak else '',
                assembly_well=source_well,
                idt_well=original,insert_name=insert_name,expected_seq=ref,untraced=False))
    if not found:raise ValueError(f'{path}: no samples found')
    return sorted(found,key=lambda r:r['sample_number'])


def read_miniprep_plate(path):
    """Optional second physical plate map: well,sample_name (one row per well)."""
    if not path.is_file():return None
    with path.open(newline='',encoding='utf-8-sig') as handle:
        reader=csv.DictReader(handle)
        if not {'well','sample_name'}.issubset(set(reader.fieldnames or [])):
            raise ValueError(f'{path}: expected headers well,sample_name')
        by_colony={};seen_wells=set()
        for row in reader:
            well=(row.get('well') or '').strip().upper()
            name=(row.get('sample_name') or '').strip().upper()
            if not re.fullmatch(r'[A-H](?:[1-9]|1[0-2])',well):
                raise ValueError(f'{path}: invalid miniprep position {well!r}')
            if well in seen_wells:raise ValueError(f'{path}: duplicated miniprep position {well}')
            seen_wells.add(well)
            if not name or name=='BLANK':continue
            if name in by_colony:raise ValueError(f'{path}: duplicate miniprep sample {name}')
            by_colony[name]=well
    return by_colony


def samples_from_sequencing_map(plate_map,eblocks):
    """Map physical sequencing wells to eBlocks using colony identifiers."""
    found=[];seen=set()
    for physical,name in plate_map.items():
        name=name.upper()
        if name in ('BLANK','EMPTY','-',''):continue
        if name!='UNKNOWN' and name in seen:raise ValueError(f'Duplicate sequencing colony {name}')
        seen.add(name)
        num='ABCDEFGH'.index(physical[0])*12+int(physical[1:])
        if name=='UNKNOWN':
            found.append(dict(plate='mixed',chain='unknown',sample_number=num,
                sequencing_well=physical,sample_name=name,colony='',restreak_colony='',
                assembly_well='',idt_well='',insert_name='',expected_seq='',untraced=True))
            continue
        m=re.fullmatch(r'([A-H](?:[1-9]|1[0-2]))C(\d+)(?:C(\d+))?',name)
        if not m:raise ValueError(f'Sequencing Plate {physical}: invalid colony name {name}')
        source,colony,restreak=m.groups()
        original=RELOCATIONS.get(source,source)
        if original not in eblocks:raise ValueError(f'Sequencing Plate {physical}: {name} has no reference insert')
        insert,ref=eblocks[original]
        found.append(dict(plate='mixed',chain='TCRa' if original[0] in 'ABCD' else 'TCRb',
            sample_number=num,sequencing_well=physical,sample_name=name,
            colony=int(colony),restreak_colony=int(restreak) if restreak else '',
            assembly_well=source,idt_well=original,insert_name=insert,
            expected_seq=ref,untraced=False))
    if not found:raise ValueError('Sequencing Plate: no colony samples found')
    return sorted(found,key=lambda s:s['sample_number'])


def stock_locator(plate_map):
    """Return colony name -> physical well, including restreak descendants."""
    out={}
    for well,name in plate_map.items():
        if name in out:raise ValueError(f'Colony {name} occurs twice on one stock plate')
        out[name]=well
    return out


def source_for_colony(name,locations):
    if name in locations:return name,locations[name]
    return '',''


def get_seq(path):
    lines=path.read_text(encoding='utf-8-sig').splitlines()
    seq=''.join(line.strip() for line in lines if line.strip() and not line.lstrip().startswith('>')).upper()
    seq=re.sub(r'\s+','',seq)
    if not seq or not re.fullmatch('[ACGTN]+',seq):raise ValueError(f'Unrecognized FASTA: {path}')
    return seq


def get_bases(path):
    positions=[]; seq=[]; percentages=[]
    with path.open(newline='',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            try:
                pos=int(row['Position']);base=row['Consensus Base'].strip().upper()
                percent=float(row['Consensus (%)'])
            except (ValueError,KeyError,TypeError):continue
            if base not in 'ACGTN' or len(base)!=1:continue
            positions.append(pos);seq.append(base);percentages.append(percent)
    if not seq:raise ValueError('No usable base calls in '+str(path))
    return ''.join(seq),positions,percentages


def get_alleles(path):
    """Read A/C/G/T percent profiles in exactly the same row order as get_bases."""
    profiles=[]
    with path.open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f)
        cols={base:f'{base} (%)' for base in 'ACGT'}
        if not set(cols.values()).issubset(reader.fieldnames or []):return None
        for row in reader:
            try:
                int(row['Position'])
                base=row['Consensus Base'].strip().upper()
                float(row['Consensus (%)'])
                if base not in 'ACGTN' or len(base)!=1:continue
                profiles.append({b:float(row[col]) for b,col in cols.items()})
            except (ValueError,KeyError,TypeError):continue
    return profiles


def neighbor_minor_allele_evidence(aligner, reference, consensus, alleles, neighbor_reference):
    """Test if an adjacent construct's distinctive bases occur as minor alleles.

    Returns (informative sites, supporting sites, median percentage), or None.
    All sequence coordinates are aligned; no offset assumptions are made.
    """
    if not alleles or len(alleles)!=len(consensus):return None
    pairer=PairwiseAligner(mode='global')
    pairer.match_score=ALIGN_MATCH;pairer.mismatch_score=ALIGN_MISMATCH
    pairer.open_gap_score=ALIGN_GAP_OPEN;pairer.extend_gap_score=ALIGN_GAP_EXTEND
    differences={}
    aligned=pairer.align(reference,neighbor_reference)[0].indices
    for i,j in zip(*aligned):
        if i>=0 and j>=0 and reference[int(i)]!=neighbor_reference[int(j)]:
            differences[int(i)]=neighbor_reference[int(j)]
    if len(differences)<NEIGHBOR_MIN_INFORMATIVE_SITES:return None
    n=len(consensus);subject=consensus+consensus[:min(n,len(reference)+30)]
    variants=[('+',reference),('-',str(Seq(reference).reverse_complement()))]
    best=None
    for strand,query in variants:
        alignment=aligner.align(subject,query)[0]
        pairs=[(int(s),int(q)) for s,q in zip(*alignment.indices) if s>=0 and q>=0]
        if len({q for _,q in pairs})<len(reference)*0.95:continue
        matches=sum(subject[s]==query[q] for s,q in pairs)
        score=matches/max(1,len(pairs))
        if best is None or score>best[0]:best=(score,strand,pairs)
    if best is None:return None
    _,strand,pairs=best
    comp=str.maketrans('ACGT','TGCA')
    observed=[]
    for s,q in pairs:
        idx=q if strand=='+' else len(reference)-1-q
        if idx not in differences:continue
        target=differences[idx] if strand=='+' else differences[idx].translate(comp)
        principal=reference[idx] if strand=='+' else reference[idx].translate(comp)
        profile=alleles[s%n]
        if profile.get(principal,0)<50:continue
        observed.append(profile.get(target,0.0))
    if len(observed)<NEIGHBOR_MIN_INFORMATIVE_SITES:return None
    support=sum(x>=NEIGHBOR_MINOR_ALLELE_THRESHOLD for x in observed)
    median=statistics.median(observed)
    if median<NEIGHBOR_MINOR_ALLELE_THRESHOLD or support/len(observed)<NEIGHBOR_MIN_SUPPORTING_FRACTION:
        return None
    return len(observed),support,round(median,2)


def make_aligner():
    aligner=PairwiseAligner(mode='local')
    aligner.match_score=ALIGN_MATCH
    aligner.mismatch_score=ALIGN_MISMATCH
    aligner.open_gap_score=ALIGN_GAP_OPEN
    aligner.extend_gap_score=ALIGN_GAP_EXTEND
    return aligner


def evaluate(aligner, reference, plasmid, include_query_indices=False):
    """Align intended eBlock (reference) to entire consensus circular plasmid.
    Duplicate the first ~reference length bases to allow origin-spanning alignments.
    Return reference coverage, mismatches, indels, and subject indexes.
    """
    n=len(plasmid)
    subject=plasmid+plasmid[:min(n,len(reference)+30)]
    options=[]
    for strand,query in [('+',reference),('-',str(Seq(reference).reverse_complement()))]:
        al=aligner.align(subject,query)[0]
        pairs=al.indices
        matches=mismatches=insertions=deletions=0
        aligned_ref=set();mapped=[]
        subject_positions=[]
        for s,q in zip(pairs[0],pairs[1]):
            if q>=0:aligned_ref.add(int(q))
            if s>=0 and q>=0:
                subject_positions.append(int(s)%n)
                mapped.append(int(s)%n)
                if subject[int(s)]==query[int(q)]:matches+=1
                else:mismatches+=1
            elif q>=0:deletions+=1
            elif s>=0:insertions+=1
        coverage=100*len(aligned_ref)/len(reference)
        identity=100*matches/max(1,matches+mismatches+insertions+deletions)
        options.append(dict(strand=strand,coverage_pct=coverage,identity_pct=identity,
            matches=matches,mismatches=mismatches,insertions_bp=insertions,deletions_bp=deletions,
            aligned_expected_bp=len(aligned_ref),query_indices=sorted(set(mapped)),
            region_start_1based=min(subject_positions)+1 if subject_positions else None,
            region_end_1based=max(subject_positions)+1 if subject_positions else None))
    return max(options,key=lambda d:(d['coverage_pct']>=MIN_EXPECTED_COVERAGE,d['identity_pct'],d['coverage_pct'],d['matches']))


def accepted_reference_sequences(well, reference):
    """Permit only the specific TCRb G->A substitution at index len(ref)-5."""
    variants = [reference]
    if ALLOW_TCRB_JUNCTION_G_TO_A and well[0] in 'EFGH':
        idx = len(reference) - 5
        if idx < 0 or reference[idx] != 'G':
            raise ValueError(f'TCRb junction exception cannot apply to {well}')
        variants.append(reference[:idx] + 'A' + reference[idx + 1:])
    return variants


@lru_cache(maxsize=256)
def translation_start(reference):
    """Find the unique motif; last ATG starts the ORF (0-based index)."""
    positions=[m.start() for m in re.finditer(TRANSLATION_START_MOTIF,reference)]
    if len(positions)!=1:
        raise ValueError(f'Expected one ATG anchor motif, found {len(positions)}')
    start=positions[0]+len(TRANSLATION_START_MOTIF)-3
    if reference[start:start+3]!='ATG':raise ValueError('Translation motif ATG mismatch')
    return start


def classify_reference_match(well,reference,plasmid,aligner=None):
    """Accept full-length ungapped matches with only synonymous coding substitutions
    and/or the specifically permitted TCRb G->A homology-arm difference.
    Return actual observed reference-oriented insert sequence and auditable edits.
    """
    if aligner is None:aligner=make_aligner()
    n=len(plasmid)
    if not n:return None
    subject=plasmid+plasmid[:min(n,len(reference)+30)]
    # A literal full-length match is already definitive: skip dynamic-programming
    # alignment for the most common case, on either strand and across the origin.
    literal_variants = [reference]
    if (ALLOW_TCRB_JUNCTION_G_TO_A and well[0] in 'EFGH'
        and len(reference) >= 5 and reference[-5] == 'G'):
        literal_variants.append(reference[:-5] + 'A' + reference[-4:])
    for variant in literal_variants:
        if variant in subject or str(Seq(variant).reverse_complement()) in subject:
            return dict(sequence=variant,
                        allowed_junction_variant=(variant != reference),
                        synonymous_mismatches=0, synonymous_changes='',
                        strand='+' if variant in subject else '-')
    starts=translation_start(reference)
    best=None
    for strand,query in (('+',reference),('-',str(Seq(reference).reverse_complement()))):
        alignment=aligner.align(subject,query)[0]
        indices=alignment.indices
        # Require ALL reference bases in one contiguous ungapped alignment.
        pairs=[(int(u),int(v)) for u,v in zip(indices[0],indices[1])]
        if len(pairs)!=len(reference) or any(u<0 or v<0 for u,v in pairs):continue
        if sorted(v for _,v in pairs)!=list(range(len(reference))):continue
        if any(pairs[i+1][0]!=pairs[i][0]+1 or pairs[i+1][1]!=pairs[i][1]+1 for i in range(len(pairs)-1)):continue
        observed=''.join(subject[u] for u,v in pairs)
        if strand=='-':observed=str(Seq(observed).reverse_complement())
        if any(base not in 'ACGT' for base in observed):continue
        differences=[i for i,(a,b) in enumerate(zip(reference,observed)) if a!=b]
        if not differences:
            return dict(sequence=observed,allowed_junction_variant=False,
                        synonymous_mismatches=0,synonymous_changes='',strand=strand)
        junction= len(reference)-5
        allowed_junction=[];coding_differences=[]
        for i in differences:
            if (ALLOW_TCRB_JUNCTION_G_TO_A and well[0] in 'EFGH'
                and i==junction and reference[i]=='G' and observed[i]=='A'):
                allowed_junction.append(i)
            else:
                coding_differences.append(i)
        if coding_differences and not ALLOW_SYNONYMOUS_SUBSTITUTIONS:continue
        if any(i<starts or i+ (3-((i-starts)%3))>len(reference) for i in coding_differences):continue
        synonymous=[];valid=True
        for codon_start in sorted({starts+3*((i-starts)//3) for i in coding_differences}):
            ref_codon=reference[codon_start:codon_start+3]
            obs_codon=observed[codon_start:codon_start+3]
            if len(ref_codon)!=3 or len(obs_codon)!=3 or str(Seq(ref_codon).translate()) != str(Seq(obs_codon).translate()):
                valid=False;break
        if not valid:continue
        for i in coding_differences:
            codon_start=starts+3*((i-starts)//3)
            synonymous.append(f'{reference[i]}{i+1}{observed[i]} '
                              f'(codon {((i-starts)//3)+1}: '
                              f'{reference[codon_start:codon_start+3]}>'
                              f'{observed[codon_start:codon_start+3]})')
        candidate=dict(sequence=observed,allowed_junction_variant=bool(allowed_junction),
                       synonymous_mismatches=len(coding_differences),
                       synonymous_changes='; '.join(synonymous),strand=strand)
        if best is None or len(coding_differences)<best['synonymous_mismatches']:
            best=candidate
    return best


def matching_reference(well,reference,plasmid,aligner=None):
    """Return observed insert if it is an approved translation-equivalent variant."""
    result=classify_reference_match(well,reference,plasmid,aligner)
    return result['sequence'] if result else None


def locate_folder(data_dir, phrase):
    exact=data_dir/phrase
    if exact.is_dir():return exact
    found=[p for p in data_dir.rglob('*') if p.is_dir() and phrase.lower() in p.name.lower()]
    if len(found)!=1:raise FileNotFoundError(f'Expected one {phrase} folder beneath {data_dir}; found {len(found)}')
    return found[0]


def find_sample_file(folder,sample_number,sample_name,extension):
    files=list(folder.rglob('*'+extension))
    # Sequencing provider often prefixes zero-padded sample number, then identifier.
    starts=[p for p in files if re.match(rf'^0*{sample_number}(?!\d)',p.stem,re.I)]
    named=[p for p in starts if re.search(rf'(?<![A-Za-z0-9]){re.escape(sample_name)}(?![A-Za-z0-9])',p.stem,re.I)]
    # Never assign another colony's file just because its plate-local number matches.
    # Number-only filenames are acceptable only if truly unlabelled.
    other_named=[p for p in starts if re.search(r'[A-H](?:1[0-2]|[1-9])C\d+(?:C\d+)?|unknown',p.stem,re.I)]
    candidates=named or ([] if other_named else starts)
    if len(candidates)==1:return candidates[0]
    if len(candidates)>1:raise ValueError(f'Ambiguous {extension} for {sample_number} {sample_name}: {candidates}')
    return None


def output_csv(path,fields,records):
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fields,extrasaction='ignore');w.writeheader();w.writerows(records)


def plate_id_from_folder(data_dir):
    match = re.fullmatch(r'\d{8}_([A-Za-z0-9_-]+)', data_dir.name)
    if not match:
        raise ValueError(f'Data directory must follow DATE_PLATEID format: {data_dir.name}')
    return match.group(1)




def load_sequencing_summary(data_dir, plate_id):
    """Load the provider's per-plate sequencing success/failure manifest."""
    path = data_dir / f'{plate_id}_summary.csv'
    if not path.is_file():
        print(f'  WARNING: {path.name} absent; sequencing failures cannot be distinguished from missing data', file=sys.stderr)
        return None
    result = {}
    with path.open(newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle)
        required = {'Sample #', 'Sample Name', 'Sample Status'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: required columns missing: {sorted(required-set(reader.fieldnames or []))}')
        for record in reader:
            num = str(record['Sample #']).strip()
            name = str(record['Sample Name']).strip().upper()
            if not num.isdigit() or not name:
                raise ValueError(f'{path}: invalid sample identifier: {num!r} {name!r}')
            key = int(num)
            if key in result:
                raise ValueError(f'{path}: duplicate sample number {key}')
            result[key] = dict(name=name, status=record['Sample Status'].strip(), size=(record.get('Sample Size') or '').strip())
    return result




def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--diagnostics',action='store_true',help='Also write one optional detailed colony CSV')
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent,
                        help='Working directory containing DATE_PLATEID/ dataset folders')
    parser.add_argument('--data-folder',action='append',help='Optional folder name, can repeat')
    parser.add_argument('--layout',type=Path,
                        help='Optional five-tab XLSX override for one dataset; default: DATASET/PLATEID_layouts.xlsx')
    a=parser.parse_args();root=a.root.resolve()
    overall_start=time.perf_counter()
    folders=[root/f for f in a.data_folder] if a.data_folder else sorted(
        p for p in root.iterdir() if p.is_dir() and re.fullmatch(r'\d{8}_[A-Za-z0-9_-]+',p.name))
    if not folders:parser.error('No DATE_PLATEID data folders found under '+str(root))
    if a.layout and len(folders)!=1:parser.error('--layout requires exactly one --data-folder')
    report_bundles=[]
    pair_refs=None
    for folder in folders:
        print('Processing '+str(folder),flush=True)
        plate_id=plate_id_from_folder(folder)
        layout_path=a.layout or (folder/f'{plate_id}_layouts.xlsx')
        if not layout_path.is_file():
            raise FileNotFoundError(f'Missing sequencing layout {layout_path}. '
                                    'Every plate needs DATASET/PLATEID_layouts.xlsx in its dataset root folder')
        plate_maps=read_run_workbook(layout_path)
        reference_file=folder/'IDT-eBlocks_v4.xlsx'
        master=load_eblocks(folder) if reference_file.is_file() else None
        eblocks=references_from_run_workbook(plate_maps['IDT-eBlocks'],master)
        these_pairs=validate_pair_references(eblocks)
        if pair_refs is None:pair_refs=these_pairs
        elif set(pair_refs)!=set(these_pairs):
            raise ValueError(f'{layout_path}: pair reference set differs between runs')
        mixed=samples_from_sequencing_map(plate_maps['Sequencing Plate'],eblocks)
        miniprep_map=stock_locator(plate_maps['Miniprep Plate'])
        unknown=[s for s in mixed if s.get('untraced')]
        summary=load_sequencing_summary(folder,plate_id)
        fasta=locate_folder(folder,'FASTA_FILES')
        per=locate_folder(folder,'PER_BASE_DATA')
        aligner=make_aligner();identified=[]
        for sample in unknown:
            rec=summary.get(sample['sample_number']) if summary else None
            if rec and rec['status'].lower()=='fail':
                finding=dict(sample_number=sample['sample_number'],
                             sequencing_well=sample['sequencing_well'],
                             sample_name='UNKNOWN',identification='sequencing failed',
                             identified_idt_well='',identified_insert='',chain='',
                             mean_consensus_pct='',plasmid_integrity='',exact_matches='',
                             closest_matches='',notes='Provider Fail treated as plasmid absent')
                attached=None
            else:
                finding,attached=identify_unknown(folder,sample,eblocks,fasta,per,aligner)
            identified.append(finding)
            if attached:mixed.append(attached)
            print(f'  Unknown {sample["sequencing_well"]}: {finding["identification"]} '
                  f'{finding["identified_idt_well"]}',flush=True)
        output=folder/'results';output.mkdir(exist_ok=True)
        known=[s for s in mixed if s['chain'] in ('TCRa','TCRb')]
        report_bundles.append(write_actionable_reports(
            folder,eblocks,known,diagnostics=a.diagnostics,
            plate_samples=[s for s in mixed if not (s.get('untraced') and s['chain']!='unknown')],
            miniprep_mapping=miniprep_map,unknown_findings=identified,
            plate_maps=plate_maps))
    report_start=time.perf_counter()
    finalize_recovery_reports(report_bundles,pair_refs or {},root)
    print(f'Final reports: {time.perf_counter()-report_start:.1f}s '
          f'| Total runtime: {time.perf_counter()-overall_start:.1f}s',flush=True)



# =================== INTEGRATED DIAGNOSTIC AND ACTION REPORTS ==================
# This stage leaves the original files intact and writes the four requested action
# lists. It compares exact sequences against ALL 60 inserts; nearest-neighbor
# alignments are only diagnostic and never qualify a colony as ready.
ACTION_FIELDS = ['chain','idt_well','assembly_well','insert_name','action',
                 'selected_sample','sequencing_well','origin_assembly_well',
                 'mean_consensus_pct','identity_pct','coverage_pct',
                 'other_candidate_samples','synonymous_mismatches','synonymous_changes','reason']
DETAIL_FIELDS = ['sample_number','sample_name','original_assembly_well','original_idt_well',
                 'sequencing_status','fasta_file','per_base_file','exact_reference_wells',
                 'exact_other_chain_wells','best_candidate_well','best_candidate_name',
                 'best_candidate_identity_pct','best_candidate_coverage_pct',
                 'best_candidate_mismatches','best_candidate_insertions_bp',
                 'best_candidate_deletions_bp','mean_consensus_pct',
                 'per_base_coverage_pct','plasmid_integrity','integrity_flagged_windows','backbone_windows_evaluated','allowed_junction_variant','synonymous_mismatches','synonymous_changes','neighbor_allele_signals','decision','notes']

def _exact_refs(seq, eblocks, aligner):
    # Definitive identification checks ALL expected inserts, regardless of chain.
    # The k-mer shortlist is reserved for approximate (non-accepted) diagnostics.
    return [well for well,(_,ref) in eblocks.items()
            if matching_reference(well,ref,seq,aligner) is not None]

def _rank_kmers(subject, eblocks):
    k=DIAGNOSTIC_KMER_SIZE
    subject=subject+subject[:600]
    kmers=set(subject[i:i+k] for i in range(max(0,len(subject)-k+1)))
    scored=[]
    for well,(_,ref) in eblocks.items():
        rev=str(Seq(ref).reverse_complement())
        for q in (ref,rev):
            score=sum(q[i:i+k] in kmers for i in range(max(0,len(q)-k+1)))
            scored.append((score,well))
    scores={}
    for val,well in scored:scores[well]=max(scores.get(well,0),val)
    return sorted(scores, key=lambda well:(scores[well],well),reverse=True)[:DIAGNOSTIC_TOP_CANDIDATES]

def _consensus_for_reference(aligner, ref, consensus, percentages):
    if consensus is None:return (None,None)
    a=evaluate(aligner,ref,consensus)
    if a['coverage_pct'] < MIN_EXPECTED_COVERAGE - 1e-7:return (None,a['coverage_pct'])
    vals=[percentages[i] for i in a['query_indices'] if i<len(percentages)]
    return (round(statistics.mean(vals),4) if vals else None,a['coverage_pct'])


def identify_unknown(data_dir, sample, eblocks, fasta_dir, per_dir, aligner):
    """Only uniquely identified full-length accepted inserts may be assigned.

    Similar but non-identical hits remain suggestions, never approved clones.
    """
    n=sample['sample_number'];name=sample['sample_name']
    f=find_sample_file(fasta_dir,n,name,'.fasta') or find_sample_file(fasta_dir,n,name,'.fa')
    b=find_sample_file(per_dir,n,name,'.csv')
    result=dict(sample_number=n,sequencing_well=sample['sequencing_well'],
        sample_name=name,identification='unresolved',identified_idt_well='',
        identified_insert='',chain='',mean_consensus_pct='',
        plasmid_integrity='',exact_matches='',closest_matches='',notes='')
    if not f:
        result.update(identification='missing FASTA',notes='No sequence available')
        return result,None
    try:
        seq=get_seq(f)
        exact=_exact_refs(seq,eblocks,aligner)
        result['exact_matches']='; '.join(f'{well} ({eblocks[well][0]})' for well in exact)
        if not exact:
            top=[]
            for well in _rank_kmers(seq,eblocks):
                stats=evaluate(aligner,eblocks[well][1],seq)
                top.append((stats['identity_pct'],stats['coverage_pct'],well))
            top.sort(reverse=True)
            result.update(identification='no accepted exact match',
                          closest_matches='; '.join(f'{w}: {ident:.2f}% identity, {cov:.1f}% coverage'
                                                    for ident,cov,w in top[:5]),
                          notes='Do not use as identified; inspect nearest matches')
            return result,None
        if len(exact)>1:
            result.update(identification='ambiguous exact match',
                          notes='Multiple expected eBlocks are sequence-indistinguishable; origin cannot be inferred')
            return result,None
        well=exact[0];accepted=classify_reference_match(well,eblocks[well][1],seq,aligner)
        result.update(identification='unique accepted insert',identified_idt_well=well,
                      identified_insert=eblocks[well][0],chain='TCRa' if well[0] in 'ABCD' else 'TCRb')
        if not b:
            result.update(identification='identified, missing per-base data',notes='Purity cannot be established')
            return result,None
        consensus,positions,pct=get_bases(b)
        mean,coverage=_consensus_for_reference(aligner,accepted['sequence'],consensus,pct)
        integrity,flagged,_=assess_backbone_integrity(aligner,accepted['sequence'],consensus,positions,pct)
        result.update(mean_consensus_pct=mean if mean is not None else '',
                      plasmid_integrity=integrity,notes=flagged)
        if mean is None:
            result['identification']='identified, incomplete per-base coverage'
            return result,None
        # No provenance is assigned to an UNKNOWN, even for a unique match.
        attached=dict(sample,chain=result['chain'],idt_well=well,
                      insert_name=eblocks[well][0],expected_seq=eblocks[well][1],
                      assembly_well='',untraced=True)
        return result,attached
    except Exception as exc:
        result.update(identification='analysis error',notes=f'{type(exc).__name__}: {exc}')
        return result,None

def assess_backbone_integrity(aligner, insert_reference, consensus, positions, percentages):
    """500-base windows entirely outside insert, in per-base positional order.

    Coordinate ranges are inclusive, 1-based provider Position values. Windows
    are created separately for each contiguous non-insert run. A short final
    window is still evaluated. The report is a consensus QC flag, NOT structural
    confirmation that the complete plasmid sequence is correct.
    """
    if not consensus or len(consensus) != len(percentages) or len(consensus) != len(positions):
        return 'not assessed', 'Incomplete per-base data', []
    mapping = evaluate(aligner, insert_reference, consensus)
    if (mapping['coverage_pct'] < MIN_EXPECTED_COVERAGE-1e-7
            or len(mapping['query_indices']) != len(insert_reference)):
        return 'not assessed', 'Insert boundary could not be located reliably', []
    masked = set(mapping['query_indices'])
    # If the insert spans the circular origin, masked positions naturally
    # occur on both ends. No excluded base is permitted into a window.
    regions=[];current=[]
    for idx in sorted(range(len(positions)), key=lambda j:positions[j]):
        if idx in masked:
            if current: regions.append(current);current=[]
            continue
        if current and positions[idx] != positions[current[-1]]+1:
            regions.append(current);current=[]
        current.append(idx)
    if current: regions.append(current)
    windows=[]
    for region in regions:
        for start in range(0,len(region),BACKBONE_WINDOW_BP):
            idxs=region[start:start+BACKBONE_WINDOW_BP]
            value=statistics.median(percentages[i] for i in idxs)
            windows.append((positions[idxs[0]], positions[idxs[-1]], round(value,3)))
    if not windows:return 'not assessed','No backbone bases outside insert',[]
    flagged=[w for w in windows if w[2]<BACKBONE_MIN_MEDIAN_CONSENSUS]
    details='; '.join(f'{a}-{b}: {v:.2f}%' for a,b,v in flagged)
    return ('follow up' if flagged else 'intact'),details,windows


def assess_plate_patterns(rows, samples, miniprep_mapping=None):
    """Assess spatial errors on the *sequencing* plate, not on IDT wells.

    An identity is eligible when a unique, accepted, full-length insert is
    identified; purity affects verification, not whether the identity is recorded.
    Consensus purity alone cannot identify the source of a contaminant.
    """
    named={s['sample_number']:s for s in samples if not s.get('untraced')}
    accepted={'ready','wrong_well_ready','impure','wrong_well_impure'}
    observed={r['sample_number']:r for r in rows
              if r.get('decision') in accepted and r.get('best_candidate_well')}

    def neighbor(n, dr, dc):
        row,col=divmod(n-1,12)
        row+=dr;col+=dc
        return row*12+col+1 if 0<=row<8 and 0<=col<12 else None

    direction={'left':(0,-1),'right':(0,1),'up':(-1,0),'down':(1,0)}
    eight_directions={(dr,dc) for dr in (-1,0,1) for dc in (-1,0,1) if (dr,dc)!=(0,0)}
    shifts=[]
    for label,(dr,dc) in direction.items():
        for group,positions in [('whole plate',set(observed))]+[
            (f'row {letter}',{n for n in observed if (n-1)//12==idx})
            for idx,letter in enumerate('ABCDEFGH')]:
            evaluated=[];matching=[]
            for n in sorted(positions):
                adjacent=neighbor(n,dr,dc)
                if adjacent not in named:continue
                expected_here=named.get(n,{}).get('idt_well')
                expected_adjacent=named[adjacent]['idt_well']
                # Repeats of the same intended insert do not establish a shift.
                if expected_adjacent==expected_here:continue
                evaluated.append(n)
                if observed[n]['best_candidate_well']==expected_adjacent:
                    matching.append(n)
            minimum=4 if group=='whole plate' else 3
            if (len(matching)>=minimum and len(evaluated)>=minimum
                    and len(matching)/len(evaluated)>=0.65):
                shifts.append(dict(direction=label,scope=group,
                                   matching=len(matching),evaluated=len(evaluated),
                                   wells=matching))
    shifts.sort(key=lambda x:(x['matching']/x['evaluated'],x['matching']),reverse=True)

    def label(n):return 'ABCDEFGH'[(n-1)//12]+str((n-1)%12+1)

    sources=defaultdict(set)
    for n,s in named.items():sources[s['idt_well']].add(n)
    adjacent_identity=[]
    wrong=[r for r in observed.values() if r['best_candidate_well']!=r['original_idt_well']]
    sample_notes={}
    for r in wrong:
        n=r['sample_number'];well=r['best_candidate_well']
        near=[source for source in sources[well]
              if source in {neighbor(n,*d) for d in eight_directions}]
        if near:
            neighbor_wells=', '.join(label(x) for x in sorted(near))
            adjacent_identity.append((n,well,neighbor_wells))
            sample_notes[n]=f'Unexpected insert {well} assigned to adjacent sequencing well(s) {neighbor_wells}; possible sequencing transfer or layout error.'

    def well_number(well):
        return 'ABCDEFGH'.index(well[0])*12+int(well[1:])

    mini_adjacent=None;mini_mixed_pairs=None
    mini_unmapped=0
    if miniprep_mapping:
        mini_unmapped=sum(r['sample_name'] not in miniprep_mapping for r in rows
                          if r['sample_name']!='UNKNOWN')
        mini_positions={r['sample_number']:well_number(miniprep_mapping[r['sample_name']])
                        for r in rows if r['sample_name'] in miniprep_mapping}
        mini_source_wells=defaultdict(set)
        for n,s in named.items():
            if n in mini_positions:mini_source_wells[s['idt_well']].add(mini_positions[n])
        mini_adjacent=[]
        for r in wrong:
            n=r['sample_number'];here=mini_positions.get(n)
            if here is None:continue
            neighbors={neighbor(here,*d) for d in eight_directions}
            nearby=sorted(mini_source_wells[r['best_candidate_well']] & neighbors)
            if nearby:
                sources_string=', '.join(label(p) for p in nearby)
                mini_adjacent.append((n,r['best_candidate_well'],sources_string))
                sample_notes[n]=(sample_notes.get(n,'')+' ' if n in sample_notes else '')+(
                    f'Miniprep {label(here)} contains unexpected insert {r["best_candidate_well"]} '
                    f'assigned to adjacent miniprep well(s) {sources_string}; possible local culture carryover.')

    mixed={n for n,r in observed.items()
           if float(r.get('mean_consensus_pct') or 0)<=PURE_MEAN_THRESHOLD}
    # Include very mixed, non-accepted reads when their purity was estimable.
    mixed.update(r['sample_number'] for r in rows
                 if r.get('mean_consensus_pct') not in (None,'')
                 and float(r['mean_consensus_pct'])<=PURE_MEAN_THRESHOLD)
    mixed_pairs=sorted((n,k) for n in mixed for k in
                       (neighbor(n,0,1),neighbor(n,1,0),neighbor(n,1,1),neighbor(n,1,-1)) if k in mixed)
    if miniprep_mapping:
        mini_mixed={mini_positions[n] for n in mixed if n in mini_positions}
        mini_mixed_pairs=sorted((n,k) for n in mini_mixed for k in
                                (neighbor(n,0,1),neighbor(n,1,0),neighbor(n,1,1),neighbor(n,1,-1)) if k in mini_mixed)
    allele_signals=[(r['sample_number'],r['neighbor_allele_signals']) for r in rows
                    if r.get('neighbor_allele_signals')]
    allele_profiles_count=sum(bool(r.get('allele_profile_available')) for r in rows)
    for n,details in allele_signals:
        sample_notes[n]=(sample_notes.get(n,'')+' ' if n in sample_notes else '')+(
            'Minor alleles match an adjacent sequencing sample: '+details+'.')
    return dict(shifts=shifts,adjacent_identity=adjacent_identity,
                wrong_count=len(wrong),mixed_count=len(mixed),
                mixed_pairs=mixed_pairs,miniprep_adjacent_identity=mini_adjacent,
                miniprep_mixed_pairs=mini_mixed_pairs,
                miniprep_unmapped=mini_unmapped,notes=sample_notes,
                neighbor_allele_signals=allele_signals,
                allele_profiles_count=allele_profiles_count,
                eligible_count=len(observed),label=label)




# Worker state is initialized once per process to minimize serialization cost.
_WORKER_CONTEXT = None
_WORKER_ALIGNER = None


def _init_sample_worker(eblocks, by_sample_num, summary, fasta_dir, per_dir, data_dir):
    global _WORKER_CONTEXT, _WORKER_ALIGNER
    _WORKER_CONTEXT = (eblocks, by_sample_num, summary, Path(fasta_dir), Path(per_dir), Path(data_dir))
    _WORKER_ALIGNER = make_aligner()


def _available_cpu_count():
    # Python 3.13+: respects process affinity. On earlier Python use affinity
    # on POSIX; Windows fallback uses the actual machine's logical CPU count.
    fn = getattr(os, 'process_cpu_count', None)
    if fn is not None:
        count = fn()
        if count:
            return count
    fn = getattr(os, 'sched_getaffinity', None)
    if fn is not None:
        try:
            return len(fn(0))
        except (OSError, AttributeError):
            pass
    return os.cpu_count() or 1


def _analyze_one_sample(sm):
    all_eblocks, by_sample_num, summary, fasta_dir, per_dir, data_dir = _WORKER_CONTEXT
    aln = _WORKER_ALIGNER
    start_wall = time.perf_counter()
    start_cpu = time.process_time()
    row = _analyze_one_sample_core(sm, all_eblocks, by_sample_num, summary,
                                   fasta_dir, per_dir, data_dir, aln)
    return row, time.perf_counter() - start_wall, time.process_time() - start_cpu


def _analyze_one_sample_core(sm, all_eblocks, by_sample_num, summary,
                             fasta_dir, per_dir, data_dir, aln):
    sn=sm['sample_name'];n=sm['sample_number'];expected=sm['idt_well']
    rec=summary.get(n) if summary else None
    result=dict(sample_number=n,sample_name=sn,original_assembly_well=sm['assembly_well'],
                original_idt_well='' if sm.get('untraced') else expected,
                sequencing_status=(rec or {}).get('status','unknown'),
                decision='review',notes='')
    if rec and rec['name']!=sn:
        result.update(decision='review',notes='Summary sample identifier disagrees with layout')
        return result
    if rec and rec['status'].lower()=='fail':
        result.update(decision='failed',notes='Provider Fail interpreted as plasmid absent')
        return result
    f=find_sample_file(fasta_dir,n,sn,'.fasta') or find_sample_file(fasta_dir,n,sn,'.fa')
    b=find_sample_file(per_dir,n,sn,'.csv')
    result.update(fasta_file=str(f.relative_to(data_dir)) if f else '',
                  per_base_file=str(b.relative_to(data_dir)) if b else '')
    if not f or not b:
        result.update(decision='review',notes='Missing FASTA or per-base file')
        return result
    try:
        seq=get_seq(f)
        consensus,positions,percent=get_bases(b)
        # Keep the expected eBlock's consensus as a separate, sample-specific
        # measurement. A colony must not disappear merely because a different
        # sample provided a better match to the expected eBlock.
        if not sm.get('untraced'):
            emean,ecover=_consensus_for_reference(aln,all_eblocks[expected][1],consensus,percent)
            result['expected_mean_consensus_pct']=emean
            result['expected_coverage_pct']=ecover
        # Fast path: the annotated expected sequence is valid. Otherwise
        # exhaustively search every TCRa and TCRb reference.
        if matching_reference(expected,all_eblocks[expected][1],seq,aln):
            exact=[expected]
        else:
            exact=_exact_refs(seq,all_eblocks,aln)
        other_chain=[w for w in exact if (w[0] in 'ABCD') != (expected[0] in 'ABCD')]
        result['exact_reference_wells']='; '.join(exact)
        result['exact_other_chain_wells']='; '.join(other_chain)
        if len(exact)==1:
            # Assign only a uniquely identified accepted insert. A cross-chain
            # hit is treated exactly as another wrong-well hit.
            chosen=exact[0]
            original_reference=all_eblocks[chosen][1]
            approved=classify_reference_match(chosen,original_reference,seq,aln)
            matched_reference=approved['sequence']
            uses_variant=approved['allowed_junction_variant']
            mean,coverage=_consensus_for_reference(aln,matched_reference,consensus,percent)
            integrity, affected, windows=assess_backbone_integrity(
                aln,matched_reference,consensus,positions,percent)
            result.update(plasmid_integrity=integrity,
                          integrity_flagged_windows=affected,
                          backbone_windows_evaluated=len(windows))
            result.update(allowed_junction_variant=uses_variant,
                          synonymous_mismatches=approved['synonymous_mismatches'],
                          synonymous_changes=approved['synonymous_changes'],
                          best_candidate_well=chosen,
                          best_candidate_name=all_eblocks[chosen][0],
                          best_candidate_identity_pct=100.0,
                          best_candidate_coverage_pct=100.0,
                          best_candidate_mismatches=0,best_candidate_insertions_bp=0,
                          best_candidate_deletions_bp=0,mean_consensus_pct=mean,
                          per_base_coverage_pct=coverage)
            # Minority-allele signatures of the constructs assigned to
            # all eight adjacent sequencing wells (diagonals included). Unlike consensus-only
            # clustering, this tests specific alternate bases.
            positions_to_check=[]
            rindex,cindex=divmod(n-1,12)
            for dr in (-1,0,1):
                for dc in (-1,0,1):
                    if dr==0 and dc==0:continue
                    rr,cc=rindex+dr,cindex+dc
                    if 0<=rr<8 and 0<=cc<12:
                        positions_to_check.append(rr*12+cc+1)
            allele_profiles=get_alleles(b)
            result['allele_profile_available']=bool(allele_profiles)
            signals=[]
            if allele_profiles:
                for adjacent in positions_to_check:
                    neighbor=by_sample_num.get(adjacent)
                    if not neighbor or neighbor['idt_well']==chosen:continue
                    neighbor_ref=all_eblocks[neighbor['idt_well']][1]
                    if neighbor_ref==matched_reference:continue
                    evidence=neighbor_minor_allele_evidence(
                        aln,matched_reference,consensus,allele_profiles,neighbor_ref)
                    if evidence:
                        sites,support,median_signal=evidence
                        seq_well='ABCDEFGH'[(adjacent-1)//12]+str((adjacent-1)%12+1)
                        signals.append(f'{seq_well} ({neighbor["idt_well"]}): '
                                       f'{median_signal:.2f}% median at {sites} sites '
                                       f'({support} supported)')
            result['neighbor_allele_signals']='; '.join(signals)
            if mean is None:
                result.update(decision='review',notes='Exact insert in FASTA, but per-base insert location incomplete')
            elif mean>PURE_MEAN_THRESHOLD:
                result.update(decision='ready' if expected==chosen and not sm.get('untraced') else 'wrong_well_ready',
                              notes='Full-length accepted insert; synonymous: '+approved['synonymous_changes']+('; allowed TCRb junction G->A' if uses_variant else ''))
            else:
                result.update(decision='impure' if expected==chosen and not sm.get('untraced') else 'wrong_well_impure',
                              notes='Full-length insert identified; consensus is impure')
        elif exact:
            result.update(decision='needs_review',
                          notes='Multiple acceptable eBlock matches: '+', '.join(exact)+
                                '; cannot assign a unique insert or recommend use')
        else:
            # Search approximate candidates for review only; never grant a 'good' call.
            candidates=_rank_kmers(seq,all_eblocks)
            if expected not in candidates:candidates.append(expected)
            scored=[]
            for well in candidates:
                stats=evaluate(aln,all_eblocks[well][1],seq)
                scored.append((stats['coverage_pct']>=MIN_EXPECTED_COVERAGE-1e-7,
                               stats['identity_pct'],stats['coverage_pct'],well,stats))
            scored.sort(key=lambda t:(t[0],t[1],t[2]),reverse=True)
            chosen=scored[0]
            match=chosen[4]
            mean,coverage=_consensus_for_reference(aln,all_eblocks[chosen[3]][1],consensus,percent)
            result.update(best_candidate_well=chosen[3],
                          best_candidate_name=all_eblocks[chosen[3]][0],
                          best_candidate_identity_pct=round(match['identity_pct'],4),
                          best_candidate_coverage_pct=round(match['coverage_pct'],4),
                          best_candidate_mismatches=match['mismatches'],
                          best_candidate_insertions_bp=match['insertions_bp'],
                          best_candidate_deletions_bp=match['deletions_bp'],
                          mean_consensus_pct=mean,per_base_coverage_pct=coverage,
                          decision='needs_review',
                          notes='No exact accepted insert match; review identity diagnostics')
            # keep complete ranked evidence quiet by default
    except Exception as ex:
        result.update(decision='review',notes=f'Analysis error: {type(ex).__name__}: {ex}')
    return result


def write_actionable_reports(data_dir, all_eblocks, layouts, diagnostics=False,
                             plate_samples=None, miniprep_mapping=None, unknown_findings=None,plate_maps=None):
    plate_id=plate_id_from_folder(data_dir)
    current=all_eblocks
    # One analysis of the physical plate, regardless of each sample's chain.
    samples=sorted(layouts,key=lambda x:x['sample_number'])
    by_sample_num={s['sample_number']:s for s in samples}
    outdir=data_dir/'results';outdir.mkdir(exist_ok=True)
    detaildir=outdir/'diagnostics'
    if diagnostics: detaildir.mkdir(exist_ok=True)
    summary=load_sequencing_summary(data_dir,plate_id)
    fasta_dir=locate_folder(data_dir,'FASTA_FILES')
    per_dir=locate_folder(data_dir,'PER_BASE_DATA')
    rows=[]
    total=len(samples)
    cpus=_available_cpu_count()
    # Avoid launching more workers than physical execution resources can
    # sustain. A moderate cap prevents memory pressure on large CPU servers.
    workers=min(total, max(1, cpus-2), 12) if total else 1
    print(f'  Analyzing {total} sequencing samples ({plate_id}; both chains)...', flush=True)
    print(f'  CPU: {cpus} available logical processors; {workers} analysis '
          f'worker{"s" if workers != 1 else ""}', flush=True)
    completed=0
    wall_samples=[]
    cpu_samples=[]
    slow_samples=[]
    stage_start=time.perf_counter()

    def receive(sm, analysis_result):
        nonlocal completed
        row, elapsed, cpu_used = analysis_result
        rows.append(row)
        wall_samples.append(elapsed)
        cpu_samples.append(cpu_used)
        slow_samples.append((elapsed, sm['sample_name']))
        completed+=1
        if completed % 10 == 0 or completed == total:
            print(f'    [{completed}/{total}] elapsed {time.perf_counter()-stage_start:.1f}s '
                  f'| latest {sm["sample_name"]}: {elapsed:.1f}s '
                  f'| mean/sample {statistics.mean(wall_samples):.1f}s', flush=True)

    context=(all_eblocks, by_sample_num, summary, fasta_dir, per_dir, data_dir)
    if workers == 1:
        _init_sample_worker(*context)
        for sm in samples:
            receive(sm, _analyze_one_sample(sm))
    else:
        # Submit only tiny sample descriptors; data structures and aligner are
        # initialized once in each process (spawn-safe on Windows).
        with ProcessPoolExecutor(max_workers=workers,
                                 initializer=_init_sample_worker,
                                 initargs=context) as pool:
            futures={pool.submit(_analyze_one_sample, sm):sm for sm in samples}
            for future in as_completed(futures):
                receive(futures[future], future.result())
    rows.sort(key=lambda row:row['sample_number'])
    analysis_wall=time.perf_counter()-stage_start
    if wall_samples:
        slowest=sorted(slow_samples,reverse=True)[:3]
        print(f'  Analysis timing: {analysis_wall:.1f}s wall '
              f'| {sum(cpu_samples):.1f}s combined worker CPU '
              f'| median {statistics.median(wall_samples):.1f}s/sample '
              f'| slowest: '+', '.join(f'{name} {elapsed:.1f}s' for elapsed,name in slowest),flush=True)
    qc_start=time.perf_counter()
    plate_qc=assess_plate_patterns(rows,samples,miniprep_mapping)
    print(f'  Plate-level QC: {time.perf_counter()-qc_start:.1f}s',flush=True)
    if diagnostics:output_csv(detaildir/'colony_diagnostics.csv',DETAIL_FIELDS,rows)
    return dict(data_dir=data_dir,plate_id=plate_id,eblocks=all_eblocks,
                samples=samples,plate_samples=plate_samples or samples,rows=rows,
                plate_qc=plate_qc,plate_maps=plate_maps or {},
                miniprep_mapping=miniprep_mapping or {},
                unknown_findings=unknown_findings or [],
                diagnostics=diagnostics)
# ===================== RECOVERY-FIRST REPORT (2026-11) =====================
REPORT_CATEGORIES=(
    'Verified pairs',
    'Verified and stocked (unpaired)',
    'Verified, not stocked (unpaired)',
    'Re-grow from patch',
    'Re-grow from glycerol',
    'Problematic',
    'Re-streak for isolation',
    'Absent',
)
REPORT_DESCRIPTIONS=(
    'Verified pure, paired alpha-beta sequences, but some may be without existing glycerol stocks (still in patch), these need to be regrown from patch and glycerol stocks made.',
    'Verified pure, unpaired sequences (alpha or beta), with existing glycerol stocks, waiting for their pair to be ready to move forward.',
    'Verified pure, unpaired sequences (alpha or beta), without existing glycerol stocks (still in patch), need to be regrown from patch and glycerol stocks made.',
    'Impure sequence with minority alleles consistent with an adjacent (including diagonal) miniprep well; regrow from patch, make a glycerol stock, miniprep, and resequence.',
    'Impure sequence with minority alleles consistent with an adjacent (including diagonal) miniprep well; regrow from glycerol, miniprep, and resequence.',
    'Needs to be re-sequenced, either a good/pure sequence found in wrong well, or sequencing failed altogether.',
    'Sequence is impure, but no adjacent miniprep-well contaminant was detected (including diagonals). The stored colony or patch may itself be mixed; re-streak for isolation and re-pick.',
    'Either no colonies found for this eBlock, or all colonies of it sequenced incorrectly (too impure or completely wrong), need to re-transform Gibson assembly.',
)
REPORT_COLUMNS=('Plate','Category','Colony','eBlock','Chain','IDT well','Gibson well',
                'Mean %','Notes','Subject','A4B7','TCR #','Pair ID',
                'Seq well','Miniprep well','Patch','Glycerol','Matched eBlock','Preferred','Adjacent miniprep contamination')


def _neighbor_miniprep_evidence(sample,observed_ref,eblocks,mini,per_dir,aligner):
    """Test read-level minority alleles for ADJACENT MINIPREP sources.

    All 8 surrounding positions (including diagonals) are checked.
    A neighboring sequence having the same consensus alone does not establish
    miniprep-stage contamination. We require discriminating alternate-base
    support using the sequencing provider's A/C/G/T fractions.
    """
    name=sample['sample_name']
    _,origin=source_for_colony(name,mini)
    if not origin:return None  # miniprep origin unknown: cannot assess adjacency
    per=find_sample_file(per_dir,sample['sample_number'],name,'.csv')
    if not per:return None
    alleles=get_alleles(per)
    if not alleles:return None
    fasta=sample.get('fasta_file')
    # Per-base consensus is loaded from the exact same sequencing sample.
    observed,_,_=get_bases(per)
    row,col='ABCDEFGH'.index(origin[0]),int(origin[1:])-1
    matches=[]
    for other_name,well in mini.items():
        if other_name==name:continue
        rr,cc='ABCDEFGH'.index(well[0]),int(well[1:])-1
        if max(abs(rr-row),abs(cc-col))!=1:continue
        match=re.fullmatch(r'([A-H](?:[1-9]|1[0-2]))C\d+(?:C\d+)?',other_name)
        if not match:continue
        refwell=RELOCATIONS.get(match[1],match[1])
        if refwell not in eblocks or eblocks[refwell][1]==observed_ref:continue
        evidence=neighbor_minor_allele_evidence(aligner,observed_ref,observed,alleles,eblocks[refwell][1])
        if evidence:
            sites,supported,signal=evidence
            matches.append(f'{well} ({other_name}, {refwell}): {signal:.1f}% alternate alleles '
                           f'at {sites} informative sites, {supported} supported')
    return '; '.join(matches)


def _report_row(name,well,chain,category='',sample='',mean='',notes='',locations=None,extra=None):
    locations=locations or {};extra=extra or {}
    info=parse_insert_identity(name)
    result={'Adjacent miniprep contamination':'','Category':category,'Colony':sample,'eBlock':name,'Chain':'alpha' if chain=='TCRa' else 'beta',
            'IDT well':well,'Gibson well':next((k for k,v in RELOCATIONS.items() if v==well),well),
            'Mean %':round(float(mean),1) if mean not in ('',None) else '',
            'Notes':notes,'Subject':info['SUBJECT'],'A4B7':info['A4B7'],
            'TCR #':info['TCR_NUMBER'],'Pair ID':info['PAIR_ID'],
            'Seq well':extra.get('sequencing_well',''),
            'Miniprep well':locations.get('miniprep',''),
            'Patch':locations.get('patch',''),
            'Glycerol':locations.get('glycerol','')}
    return result


def _plain_neighbor_signal(signal):
    """Express adjacent-miniprep allele evidence in readable, noncausal terms."""
    if signal is None:
        return 'Cannot assess: miniprep position or per-base allele data unavailable.'
    if not signal:
        return 'contaminant not from adjacent well; colony may be mixed'
    descriptions=[]
    for part in signal.split('; '):
        match=re.fullmatch(
            r'([A-H](?:[1-9]|1[0-2])) \(([^,()]+), ([A-H](?:[1-9]|1[0-2]))\): '
            r'([\d.]+)% alternate alleles at (\d+) informative sites, (\d+) supported',
            part)
        if match:
            well,colony,_,pct,sites,supported=match.groups()
            descriptions.append(
                f'Adjacent {well} ({colony}) is a possible source: '
                f'minority bases support this at {supported}/{sites} distinguishing sites '
                f'(median {float(pct):.1f}%).')
        else:
            descriptions.append('Adjacent-well allele match detected: '+part)
    return ' '.join(descriptions)


def _adjacent_status(bundle, sample, reference):
    """Returns clear diagnostic; missing data is NOT a negative result."""
    if sample is None:
        return 'Cannot assess: sequencing sample information unavailable.', None
    try:
        raw=_neighbor_miniprep_evidence(
            sample,reference,bundle['eblocks'],bundle['miniprep_mapping'],
            locate_folder(bundle['data_dir'],'PER_BASE_DATA'),make_aligner())
    except (OSError,ValueError,KeyError,TypeError) as exc:
        return 'Cannot assess: missing or unreadable allele/mapping data.', None
    return _plain_neighbor_signal(raw), raw


def _colony_recovery(bundle, read):
    """One action row for ONE sequenced colony, never one row per eBlock.

    The sole insert-purity cutoff is PURE_MEAN_THRESHOLD. For impure reads,
    an adjacent miniprep match favors regrowth, while a negative match favors
    restreaking the source material (glycerol or patch) for isolation.
    """
    expected=read.get('original_idt_well') or ''
    name=read['sample_name']
    eblocks=bundle['eblocks']
    if expected not in eblocks:
        # Untraced samples are kept separate and always visible in output.
        observed=read.get('best_candidate_well','')
        expected=observed if observed in eblocks else ''
        if not expected:
            return dict.fromkeys(REPORT_COLUMNS,'') | dict(
                Category='Problematic',Colony=name,Chain='unknown',
                Notes='Untraced sample: independently confirm identity.',
                **{'Seq well':'ABCDEFGH'[(read['sample_number']-1)//12]+str((read['sample_number']-1)%12+1)})
    observed=read.get('best_candidate_well','')
    mean=read.get('expected_mean_consensus_pct')
    if mean is None and observed==expected:
        mean=read.get('mean_consensus_pct')
    match_mean=read.get('mean_consensus_pct')
    decision=read.get('decision','review')
    if observed and observed!=expected and decision in ('wrong_well_ready','wrong_well_impure'):
        # This sample's insert is the identified alternate, not its expected one.
        mean=match_mean
    stocked=name in bundle['plate_maps']['Glycerols']
    patched=name in bundle['plate_maps']['Patches']
    mini=bundle['miniprep_mapping']
    sm=next((x for x in bundle['samples'] if x['sample_number']==read['sample_number']),None)
    loc=dict(glycerol='Yes' if stocked else '',patch='Yes' if patched else '',
             miniprep=mini.get(name,''))
    extra={'sequencing_well':sm['sequencing_well'] if sm else ''}
    notes=''
    status=''
    cat='Problematic'
    if decision=='failed':
        notes='Sequencing failed; resequence.'
    elif decision=='review' and (not read.get('fasta_file') or not read.get('per_base_file')):
        notes='Missing sequencing data; check files.'
    elif observed and observed!=expected and decision=='wrong_well_ready':
        notes=f'Expected {expected}; detected {observed} ({eblocks[observed][0]}). Confirm identity and resequence.'
    elif (observed==expected and decision=='ready' and
          match_mean is not None and match_mean>PURE_MEAN_THRESHOLD):
        integrity=read.get('plasmid_integrity','not assessed')
        qc=bundle['plate_qc']['notes'].get(read['sample_number'],'')
        shifted=any(x['scope']=='whole plate' for x in bundle['plate_qc']['shifts'])
        if integrity!='intact' or qc or shifted:
            cat='Problematic'
            notes='Backbone or plate-level QC needs verification.'
        elif stocked:
            cat='verified_stocked'
        elif patched:
            cat='verified_patch'
            notes='not stocked, still only in patch'
        else:
            cat='Problematic'
            notes='Pure sequence, but no patch or glycerol listed.'
    elif (decision in ('impure','wrong_well_impure') or
          (mean is not None and mean<=PURE_MEAN_THRESHOLD)):
        # An impure full-length consensus may still identify the intended insert.
        # A different accepted insert at low purity is NOT proof of a wrong clone.
        status,adjacent=_adjacent_status(bundle,sm,eblocks[expected][1])
        if adjacent is None:
            cat='Problematic'
            notes='Cannot assess adjacent-well contamination; check miniprep mapping and per-base allele data.'
        elif adjacent:
            if stocked:
                cat='Re-grow from glycerol'
            elif patched:
                cat='Re-grow from patch'
            else:
                cat='Absent'
                notes='No patch or glycerol recovery source listed.'
        else:
            if stocked or patched:
                cat='Re-streak for isolation'
                notes='Restreak from glycerol stock.' if stocked else 'Restreak from patch.'
            else:
                cat='Absent'
                notes='No patch or glycerol recovery source listed.'
        if observed and observed!=expected and cat not in ('Absent','Problematic'):
            notes='Insert identity uncertain; verify after isolating a new colony.'
    else:
        cat='Problematic'
        notes='Unresolved sequencing or insert identity; review diagnostic data.'
    row=_report_row(eblocks[expected][0],expected,
                    'TCRa' if expected[0] in 'ABCD' else 'TCRb',
                    cat,name,mean,notes,loc,extra)
    row['Adjacent miniprep contamination']=status
    row['Matched eBlock']=(eblocks[observed][0] if observed in eblocks else '')
    row['Preferred']=''
    return row


def _console_adjacent_summary(status):
    """Short, unambiguous console form of the full CSV/HTML evidence."""
    status=str(status or '')
    if status.startswith('Adjacent '):
        matches=re.findall(r'Adjacent ([A-H](?:[1-9]|1[0-2])) \(([^()]+)\)',status)
        if matches:
            return ', '.join(f'{well} ({colony})' for well,colony in matches)
        return 'detected (see HTML report)'
    if 'Cannot assess' in status:
        return 'cannot assess'
    if 'contaminant not from adjacent well; colony may be mixed' in status:
        return 'not detected'
    return '' if not status else status[:80]


def finalize_recovery_reports(bundles, pair_refs, root):
    """ONE report for all input sequencing plates, with global pair decisions.

    Keep independent per-plate mapping and QC, and one row for every sequenced
    colony. Only create missing-eBlock placeholders after all runs are merged.
    """
    if not bundles:
        raise ValueError('No sequencing datasets were analyzed')
    reference=bundles[0]['eblocks']
    for bundle in bundles[1:]:
        if {well:(name,seq.upper()) for well,(name,seq) in bundle['eblocks'].items()} != {
                well:(name,seq.upper()) for well,(name,seq) in reference.items()}:
            raise ValueError('Sequencing plates have differing eBlock sequences; '
                             'cannot safely combine them into one TCR pairing report')
    actions=[]
    observed_wells=set()
    represented_chains=set()
    for bundle in bundles:
        bundle['actions']=[]
        for sample in bundle['samples']:
            if sample.get('chain') in ('TCRa','TCRb'):
                represented_chains.add(sample['chain'])
        for read in bundle['rows']:
            if read.get('original_idt_well'):
                observed_wells.add(read['original_idt_well'])
            row=_colony_recovery(bundle,read)
            row['Plate']=bundle['plate_id']
            actions.append(row)
            bundle['actions'].append(row)
        for finding in bundle['unknown_findings']:
            if finding.get('sample_name') in {r['Colony'] for r in bundle['actions']}:
                continue
            row=dict.fromkeys(REPORT_COLUMNS,'')
            row.update(Plate=bundle['plate_id'],Category='Problematic',
                       Colony=finding.get('sample_name','UNKNOWN'),
                       eBlock=finding.get('identified_insert') or 'Unknown origin',
                       Chain=(finding.get('chain') or 'unknown').replace('TCRa','alpha').replace('TCRb','beta'),
                       Notes='Untraced colony; confirm identity before use.',
                       **{'Seq well':finding.get('sequencing_well','')})
            actions.append(row)
            bundle['actions'].append(row)
    # Missing inserts are evaluated globally, never independently per plate.
    for well,(name,_) in reference.items():
        chain='TCRa' if well[0] in 'ABCD' else 'TCRb'
        if well in observed_wells or chain not in represented_chains:
            continue
        row=_report_row(name,well,chain,'Absent','','',
                        'No colony submitted on any analyzed sequencing plate; retransform Gibson.')
        row.update(Plate='',**{'Matched eBlock':'','Preferred':''})
        actions.append(row)
    def rank(row):
        ranks={'verified_stocked':7,'verified_patch':6,
               'Re-grow from glycerol':5,'Re-grow from patch':4,
               'Re-streak for isolation':3,'Problematic':2,'Absent':1}
        return (ranks.get(row['Category'],0),float(row['Mean %'] or 0))
    choices=defaultdict(list)
    for row in actions:
        if row.get('IDT well') and row.get('Colony') and row.get('Pair ID'):
            choices[(row['Pair ID'],row['Chain'])].append(row)
    selected={key:max(items,key=rank) for key,items in choices.items()}
    ready={pair for pair in pair_refs if
           selected.get((pair,'alpha'),{}).get('Category') in ('verified_stocked','verified_patch') and
           selected.get((pair,'beta'),{}).get('Category') in ('verified_stocked','verified_patch')}
    selected_ids={id(row) for row in selected.values()}
    for row in actions:
        if row['Category'] in ('verified_stocked','verified_patch'):
            if row['Pair ID'] in ready:
                row['Category']='Verified pairs'
            else:
                row['Category']=('Verified and stocked (unpaired)' if
                                 row['Category']=='verified_stocked' else
                                 'Verified, not stocked (unpaired)')
        if row['Category'] not in ('Problematic','Absent') and id(row) in selected_ids:
            row['Preferred']='Yes'
    actions.sort(key=lambda r:(REPORT_CATEGORIES.index(r['Category']),
                               str(r.get('Pair ID','')),str(r.get('Chain','')),
                               str(r.get('eBlock','')),str(r.get('Plate','')),
                               str(r.get('Colony',''))))
    by_well=defaultdict(list)
    for row in actions:
        if row.get('IDT well'):
            by_well[row['IDT well']].append(row)
    retransform={well for well,records in by_well.items()
                 if records and all(r['Category']=='Absent' for r in records)}
    combined=dict(plate_id=', '.join(b['plate_id'] for b in bundles),
                  eblocks=reference,actions=actions,plates=bundles,
                  verified_pairs={pair:{chain:selected[(pair,chain)] for chain in ('alpha','beta')}
                                  for pair in sorted(ready)},
                  retransform_wells=retransform)
    out=root/'results'
    out.mkdir(parents=True,exist_ok=True)
    output_csv(out/'PLASMID_ACTIONS.csv',REPORT_COLUMNS,actions)
    render_recovery_html(out/'PLASMID_REPORT.html',combined,ready)
    # Old per-plate reports would falsely imply that pairing was assessed there.
    # Remove only the two previously generated report files, leaving diagnostics intact.
    for bundle in bundles:
        for filename in ('PLASMID_ACTIONS.csv','PLASMID_REPORT.html'):
            old=bundle['data_dir']/'results'/filename
            if old.exists() and old.resolve() != (out/filename).resolve():
                old.unlink()
    print('FINAL CLASSIFICATIONS — all sequencing plates',flush=True)
    for bundle in bundles:
        print(f'  Plate {bundle["plate_id"]}',flush=True)
        by_number={(r['Plate'],r['Colony']):r for r in bundle['actions'] if r['Colony']}
        for read in sorted(bundle['rows'],key=lambda item:item['sample_number']):
            row=by_number.get((bundle['plate_id'],read['sample_name']))
            if row is None:continue
            percentage=f'{row["Mean %"]:.1f}%' if row['Mean %']!='' else 'N/A'
            diagnostic=_console_adjacent_summary(row.get('Adjacent miniprep contamination',''))
            extra=f' | Adjacent contaminant: {diagnostic}' if diagnostic else ''
            print(f'    {row["Colony"]:<14} {percentage:>6}  {row["Category"]}{extra}',flush=True)
    counts=Counter(row['Category'] for row in actions)
    print(f'  {len(bundles)} plate(s), {sum(len(b["rows"]) for b in bundles)} sequenced colonies '
          f'-> {len(actions)} combined report rows',flush=True)
    print('  '+', '.join(f'{k}: {counts[k]}' for k in REPORT_CATEGORIES if counts[k]),flush=True)
    print(f'  Combined outputs: {out / "PLASMID_ACTIONS.csv"} and '
          f'{out / "PLASMID_REPORT.html"}',flush=True)

def render_recovery_html(destination,bundle,ready_pairs):
    from html import escape as esc
    actions=bundle['actions']
    by_idt={r['IDT well']:r for r in actions if r.get('Preferred')=='Yes'}
    for record in actions:
        if record['IDT well'] and record['IDT well'] not in by_idt:
            by_idt[record['IDT well']]=record
    def sequencing_failed(read):
        # The provider can report failure without supplying any sequence files.
        # Do not expose a misleading category or nonexistent purity in this case.
        return bool(read) and (read.get('decision')=='failed' or
                               (not read.get('fasta_file') and not read.get('per_base_file')))
    def purity_label(value):
        try:
            return f'{float(value):.1f}%' if value is not None and value != '' else 'not available'
        except (ValueError, TypeError):
            return 'not available'
    def fmt(s):return esc(str(s if s is not None else ''))
    def plate(rows,title,subtitle,standalone=False):
        wells=''
        for letter in 'ABCDEFGH':
            for col in range(1,13):
                pos=f'{letter}{col}'
                value,cat,tooltip=rows.get(pos,('','', 'Empty well'))
                group=('retransform' if cat=='Retransform' else 'verified' if cat.startswith('Verified')
                       else 'regrow' if cat.startswith('Re-grow')
                       else 'problem' if cat in ('Problematic','Re-streak for isolation')
                       else 'absent' if cat=='Absent' else 'empty')
                short=value if len(value)<=15 else value[:13]+'…'
                wells+=f'<div class="well {group}" title="{fmt(tooltip)}"><small>{pos}</small><b>{fmt(short)}</b></div>'
        attrs='' if standalone else f' data-panel="{fmt(title)}" hidden'
        return (f'<section class="panel plate"{attrs}><h2>{fmt(title)}</h2>'
                f'<p class="sub">{fmt(subtitle)}</p><div class="plate-grid">{wells}</div></section>')
    panels=[]
    panel_titles=[]
    for run in bundle['plates']:
        pid=run['plate_id']
        samples=run['plate_samples']
        plate_maps=run['plate_maps']
        category_for_colony={r['Colony']:r for r in run['actions'] if r['Colony']}
        raw_by_num={r['sample_number']:r for r in run['rows']}
        raw_by_colony={r['sample_name']:r for r in run['rows']}
        seq={}
        for sample in samples:
            pos=sample['sequencing_well'];name=sample['sample_name']
            read=raw_by_num.get(sample['sample_number'],{})
            category=category_for_colony.get(name,{}).get('Category','')
            value=read.get('expected_mean_consensus_pct')
            if value is None or value=='':value=read.get('mean_consensus_pct')
            action=category_for_colony.get(name,{})
            contamination=action.get('Adjacent miniprep contamination','')
            if sequencing_failed(read):
                tooltip='sequencing failed'
            else:
                tooltip=f'{name} | {category or read.get("decision","")} | {purity_label(value)} mean'
                if contamination:tooltip+=f' | Adjacent miniprep: {contamination}'
            seq[pos]=(name,category,tooltip)
        title=f'{pid} Sequencing plate'
        panels.append(plate(seq,title,'Physical sequencing positions for this plate.'))
        panel_titles.append(title)
        physical={}
        for pos,name in plate_maps['Miniprep Plate'].items():
            row=category_for_colony.get(name)
            cat=row['Category'] if row else ''
            if sequencing_failed(raw_by_colony.get(name)):
                tooltip='sequencing failed'
            else:
                tooltip=f'{name} | {cat or "not selected"} | {purity_label(row.get("Mean %") if row else None)} mean'
                contamination=row.get('Adjacent miniprep contamination','') if row else ''
                if contamination:tooltip+=f' | Adjacent miniprep: {contamination}'
            physical[pos]=(name,cat,tooltip)
        title=f'{pid} Miniprep plate'
        panels.append(plate(physical,title,'Physical miniprep positions for this plate.'))
        panel_titles.append(title)
    idt={};gibson={}
    for well,(name,ref) in bundle['eblocks'].items():
        row=by_idt.get(well)
        cat=row['Category'] if row else ''
        idt[well]=(name,cat,f'{name} | {cat or "not on this sequencing plate"}')
        assemble=next((src for src,dest in RELOCATIONS.items() if dest==well),well)
        gibson[assemble]=(well,cat,f'{name} | {cat or "not on this sequencing plate"}')
    panels.extend((plate(idt,'IDT-eBlocks','Original insert/reference positions.'),
                   plate(gibson,'Gibson assembly','Assembly wells after the defined IDT-to-Gibson remapping.')))
    panel_titles.extend(('IDT-eBlocks','Gibson assembly'))
    grouped=[]
    for category_number,category in enumerate(REPORT_CATEGORIES,1):
        included=[r for r in actions if r['Category']==category]
        if not included:continue
        lines=''.join('<tr><td>'+fmt(r['Colony'] or '—')+'</td><td><b>'+fmt(r['eBlock'])+'</b>'
                      '<small>'+fmt(r['Chain'])+(' · preferred' if r.get('Preferred')=='Yes' else '')+'</small></td><td>'+fmt(r['Plate'])+'</td><td>'+fmt(r['Pair ID'])+'</td><td>'+fmt(r['IDT well'])+'</td><td>'+fmt(r['Gibson well'])+
                      '</td><td>'+fmt(f"{r['Mean %']:.1f}%" if r['Mean %']!='' else '—')+'</td><td>'+fmt(r.get('Adjacent miniprep contamination',''))+'</td><td>'+fmt(r['Notes'])+
                      '</td></tr>' for r in included)
        grouped.append(f'<section class="section"><h2>{category_number}. {fmt(category)} <span class="count">{len(included)}</span></h2>'
                       f'<p class="category-description">{fmt(REPORT_DESCRIPTIONS[category_number-1])}</p>'
                       '<div class="table-wrap"><table><thead><tr><th>Colony</th><th>eBlock / chain</th><th>Sequencing plate</th><th>Pair ID</th>'
                       '<th>IDT</th><th>Gibson</th><th>Mean</th><th>Adjacent miniprep contamination</th><th>Notes</th></tr></thead>'
                       f'<tbody>{lines}</tbody></table></div></section>')
    counts=Counter(r['Category'] for r in actions)
    overview=''.join(f'<div class="stat"><strong>{counts[c]}</strong><span>{i}. {fmt(c)}</span></div>'
                     for i,c in enumerate(REPORT_CATEGORIES,1))
    tabs=''.join(f'<button type="button" onclick="switchPlate({i})" class="{"active" if i==0 else ""}">{fmt(title)}</button>'
                 for i,title in enumerate(panel_titles))
    html='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>TCR plasmid action report</title><style>
    :root{--bg:#f2f5f9;--ink:#14273c;--line:#d9e1ec;--muted:#64768b}*{box-sizing:border-box}
    body{font:14px/1.5 system-ui,-apple-system,Segoe UI,sans-serif;color:var(--ink);background:var(--bg);margin:0}
    main{max-width:1320px;padding:24px;margin:auto}h1{font-size:29px;margin:0}h2{font-size:19px;margin:0 0 12px}
    .sub,.category-description{color:var(--muted);margin:6px 0 18px}.stats{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin:20px 0}
    .stat,.section,.panel{background:white;border:1px solid var(--line);border-radius:12px;padding:18px}
    .stat strong{font-size:28px;display:block}.stat span{color:var(--muted);font-size:12px}
    .section,.panel{margin:18px 0}.count{font-size:13px;background:#edf2f8;border-radius:20px;padding:3px 10px}
    .table-wrap{overflow:auto}table{border-collapse:collapse;width:100%}th{text-align:left;color:var(--muted);font-size:12px}
    th,td{padding:10px;border-top:1px solid var(--line);vertical-align:top}td small{display:block;color:var(--muted)}
    td:last-child{min-width:250px}.tabs{display:flex;gap:7px;flex-wrap:wrap}.tabs button{padding:9px 11px;background:#e5ebf4;border:1px solid #cdd7e5;border-radius:8px;cursor:pointer}
    .tabs button.active{background:#1a527d;color:white}.plate-grid{display:grid;grid-template-columns:repeat(12,minmax(76px,1fr));gap:5px;min-width:950px}
    .plate{overflow-x:auto}.well{min-height:69px;border:1px solid #cbd6e5;border-radius:6px;padding:5px;background:#f8fafc;overflow:hidden}
    .well small{font-size:10px;color:#54677c;display:block}.well b{font-size:11px;overflow-wrap:anywhere}
    .well.verified{background:#c9ecd7}.well.regrow{background:#ffecb9}.well.problem{background:#fbd0ca}.well.absent{background:#e0e3e8}
    .well.retransform{background:#f6b5aa;border:2px solid #b43f30}
    .legend{display:flex;flex-wrap:wrap;gap:14px;margin:12px 0}.dot{width:12px;height:12px;border-radius:3px;display:inline-block;margin-right:4px}
    @media(max-width:750px){main{padding:12px}.stats{grid-template-columns:repeat(2,1fr)}}
    @media print{.tabs{display:none}.plate{break-before:page}.panel[hidden]{display:block!important}}
    </style></head><body><main>'''
    html+=f'<h1>TCR plasmid recovery report</h1><p class="sub">Sequencing plates {fmt(bundle["plate_id"])} · Combined results · Every sequenced colony is listed. Preferred candidates are identified in the CSV. Pure means mean insert consensus &gt;{PURE_MEAN_THRESHOLD:g}%.</p>'
    html+=f'<section class="stats">{overview}</section>'
    verified_pairs=bundle.get('verified_pairs',{})
    if verified_pairs:
        pair_table=''.join(
            '<tr><td><b>'+fmt(pair)+'</b></td>'+
            ''.join('<td>'+fmt(chains[chain]['Colony'])+'<small>Plate '+
                    fmt(chains[chain]['Plate'])+' · '+fmt(chains[chain]['eBlock'])+
                    '</small></td>' for chain in ('alpha','beta'))+'</tr>'
            for pair,chains in verified_pairs.items())
        html+=('<section class="section"><h2>Verified alpha–beta pairs '
               f'<span class="count">{len(verified_pairs)}</span></h2>'
               '<p class="sub">Each row gives the selected alpha and beta colonies, '
               'even when they were sequenced on different plates.</p>'
               '<div class="table-wrap"><table><thead><tr><th>TCR pair</th>'
               '<th>Alpha colony</th><th>Beta colony</th></tr></thead><tbody>'
               +pair_table+'</tbody></table></div></section>')
    html+='<section class="section"><h2>Plate gallery</h2><p class="sub">Hover to inspect colony identity, insert purity, and adjacent-miniprep contamination evidence. Click a tab to switch physical maps. Patch and glycerol availability is recorded by colony ID, not by well.</p>'
    html+='<div class="tabs">'+tabs+'</div><div class="legend"><span><i class="dot" style="background:#c9ecd7"></i>Verified</span><span><i class="dot" style="background:#ffecb9"></i>Re-grow</span><span><i class="dot" style="background:#fbd0ca"></i>Problematic</span><span><i class="dot" style="background:#e0e3e8"></i>Absent</span></div></section>'
    html+='<section class="section"><h2>Plate-level checks</h2>'
    for run in bundle['plates']:
        qc=run['plate_qc']
        whole=[s for s in qc['shifts'] if s['scope']=='whole plate']
        shift_note=('Possible whole-plate shift: '+', '.join(
            f'{item["direction"]} ({item["matching"]}/{item["evaluated"]})'
            for item in whole) if whole else 'No strong whole-plate one-well shift detected.')
        html+=(f'<p><b>{fmt(run["plate_id"])}</b>: {fmt(shift_note)} '
               f'{qc["wrong_count"]} unexpected accepted insert identities; '
               f'{len(qc["miniprep_adjacent_identity"])} match an adjacent miniprep well; '
               f'{qc["mixed_count"]} low-purity reads, with '
               f'{len(qc["miniprep_mixed_pairs"])} adjacent low-purity miniprep pairs.</p>')
    html+='</section>'
    html+=''.join(panels)+''.join(grouped)
    html+='<p class="sub">Mean insert consensus is rounded to 0.1%. Adjacent miniprep evidence includes all 8 surrounding wells, including diagonals, and uses read-level alternate-allele support. All recovery candidates require independent resequencing. Backbone 500-bp median-consensus QC is retained in the diagnostics.</p>'
    # Final, permanently visible Gibson map highlights only assemblies for
    # which all available colony-level outcomes are Absent. No recoverable,
    # verified, or Problematic/pending-resequencing candidate is overwritten.
    retransform_targets=bundle.get('retransform_wells',set())
    retransform_map={}
    for idt_well,(insert_name,_) in bundle['eblocks'].items():
        if idt_well not in retransform_targets:
            continue
        assembly_well=next((src for src,dest in RELOCATIONS.items() if dest==idt_well),idt_well)
        retransform_map[assembly_well]=(idt_well,'Retransform',
            f'{assembly_well}: retransform Gibson assembly for {insert_name} (IDT {idt_well})')
    message=(f'{len(retransform_map)} Gibson assemblies require retransformation. Highlighted wells are the original assembly positions.'
             if retransform_map else
             'No Gibson assemblies currently require retransformation based on the available sequencing runs.')
    html+=plate(retransform_map,'Gibson assemblies to retransform',message,standalone=True)
    html+='''</main><script>function switchPlate(index){document.querySelectorAll('[data-panel]').forEach((el,i)=>el.hidden=i!==index);document.querySelectorAll('.tabs button').forEach((el,i)=>el.classList.toggle('active',i===index));}</script></body></html>'''
    # First plate is visible when the offline HTML opens.
    html=html.replace('data-panel="'+fmt(panel_titles[0])+'" hidden', 'data-panel="'+fmt(panel_titles[0])+'"')
    destination.write_text(html,encoding='utf-8')

if __name__=='__main__':main()
