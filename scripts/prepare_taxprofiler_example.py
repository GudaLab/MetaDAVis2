"""Copy compact GSE113540 profiles and an offline subset of their NCBI taxonomy."""
from pathlib import Path
from array import array
import csv
import hashlib
import shutil

SOURCE = Path(__file__).resolve().parents[2] / 'taxprofiler_run'
DEST = Path(__file__).resolve().parents[1] / 'www/example_data/taxprofiler/GSE113540'
DEST.mkdir(parents=True, exist_ok=True)
# Exclude the removed profiler even when refreshing an older example bundle.
if (DEST / 'ganon').is_dir():
    shutil.rmtree(DEST / 'ganon')
for old_profile in (DEST / 'taxpasta').glob('ganon_*.tsv'):
    old_profile.unlink()
sources = [p for p in (SOURCE / 'results/taxpasta').glob('*.tsv')
           if not p.name.startswith('ganon_')]
sources += [SOURCE / 'results' / p for p in [
    'metaphlan/metaphlan_metaphlan_vJun23_combined_reports.txt',
    'sylph/sylph_sylph_gtdb_r226_combined_reports.tsv',
    'motus/motus_motus_db_combined_reports.txt',
    'pipeline_info/nf_core_taxprofiler_software_mqc_versions.yml']]
records, wanted = [], set()
for src in sources:
    destinations = [DEST / src.relative_to(SOURCE / 'results')]
    if src.parent.name == 'taxpasta':
        destinations.append(DEST / src.name.split('_', 1)[0] / src.name)
    for dst in destinations:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        records.append([str(dst.relative_to(DEST)), str(src), src.stat().st_size,
                        hashlib.sha256(dst.read_bytes()).hexdigest()])
    if src.parent.name == 'taxpasta':
        with src.open() as h:
            wanted.update(int(r['taxonomy_id']) for r in csv.DictReader(h, delimiter='\t'))
metadata = SOURCE.parent / 'metadata.tsv'
shutil.copy2(metadata, DEST / 'metadata.tsv')
records.append(['metadata.tsv', str(metadata), metadata.stat().st_size,
                hashlib.sha256(metadata.read_bytes()).hexdigest()])

# Compact indexed arrays avoid a large in-memory taxonomy dictionary.
rank_names = ['superkingdom', 'kingdom', 'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species']
parents, ranks = array('I', [0]), array('B', [0])
with (SOURCE / 'dbs/taxonomy/nodes.dmp').open() as h:
    for line in h:
        fields = [f.strip() for f in line.split('|')]
        taxid, parent = int(fields[0]), int(fields[1])
        if taxid >= len(parents):
            size = taxid + 10000 - len(parents)
            parents.extend(array('I', [0]) * size)
            ranks.extend(array('B', [0]) * size)
        parents[taxid] = parent
        ranks[taxid] = rank_names.index(fields[2]) + 1 if fields[2] in rank_names else 0

all_ids = set(wanted)
for taxid in wanted:
    seen = set()
    while 0 < taxid < len(parents) and taxid not in seen:
        seen.add(taxid)
        all_ids.add(taxid)
        taxid = parents[taxid]
names = {}
with (SOURCE / 'dbs/taxonomy/names.dmp').open() as h:
    for line in h:
        fields = [f.strip() for f in line.split('|')]
        if fields[3] == 'scientific name' and int(fields[0]) in all_ids:
            names[int(fields[0])] = fields[1]
levels = ['Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species']
with (DEST / 'taxonomy.tsv').open('w') as h:
    writer = csv.writer(h, delimiter='\t', lineterminator='\n')
    writer.writerow(['taxonomy_id', 'name', 'rank'] + levels + [x + '_id' for x in levels])
    for taxid in sorted(wanted):
        lineage, seen, current = {}, set(), taxid
        while 0 < current < len(parents) and current not in seen:
            seen.add(current)
            rank = ranks[current]
            if rank:
                label = 'Kingdom' if rank <= 3 else rank_names[rank-1].title()
                # Prefer domain / superkingdom over eukaryotic kingdom.
                lineage[label] = current
            current = parents[current]
        rank = rank_names[ranks[taxid]-1] if 0 <= taxid < len(ranks) and ranks[taxid] else 'no rank'
        writer.writerow([taxid, names.get(taxid, 'unclassified' if taxid == 0 else 'NCBI:'+str(taxid)), rank]
                        + [names.get(lineage.get(l), '') for l in levels]
                        + [lineage.get(l, '') for l in levels])
t = DEST / 'taxonomy.tsv'
records.append(['taxonomy.tsv', 'Derived from ' + str(SOURCE / 'dbs/taxonomy'), t.stat().st_size, hashlib.sha256(t.read_bytes()).hexdigest()])
with (DEST / 'manifest.tsv').open('w') as h:
    writer = csv.writer(h, delimiter='\t', lineterminator='\n')
    writer.writerow(['file', 'source', 'bytes', 'sha256'])
    writer.writerows(records)
print(f'Bundled {len(records)} files, including profiler-specific copies and {len(wanted)} taxonomy records in {DEST}')
