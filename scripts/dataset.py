"""Проверка, повторная сборка FASTA и скачивание зафиксированных источников."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import time
import urllib.request

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "metadata/registry.json"
MAIN = ROOT / "data/Rhodococcus_16S_29_strains.fasta"
ALL = ROOT / "data/Rhodococcus_16S_all_annotated_copies.fasta"


def load_registry():
    return json.loads(REGISTRY.read_text(encoding="utf-8"))


def source_records(row):
    path = ROOT / "sources" / row["rna_source"].rsplit("/", 1)[1]
    content = path.read_bytes()
    if hashlib.md5(content).hexdigest() != row["rna_md5"]:
        raise ValueError(f"Не совпала MD5: {path.name}")
    return [record for record in SeqIO.parse(io.StringIO(gzip.decompress(content).decode()), "fasta")
            if "[product=16S ribosomal RNA]" in record.description]


def build_records():
    selected, copies = [], []
    for row in load_registry():
        source = source_records(row)
        if len(source) != row["annotated_16S_features_in_selected_assembly"]:
            raise ValueError(f"Изменилось число участков: {row['label']}")
        for record in source:
            locus = re.search(r"\[locus_tag=(.*?)\]", record.description)[1]
            location = re.search(r"\[location=(.*?)\]", record.description)[1]
            accession = record.id.split("|")[1].split("_rrna_")[0]
            partial = bool(re.search(r"[<>]", location))
            description = (f"accession={accession} locus_tag={locus} location={location} "
                           f"length={len(record)} partial={str(partial).lower()} assembly={row['assembly']}")
            copies.append(SeqRecord(record.seq, id=row["label"] + "|" + locus, description=description))
        representative = row["representative"]
        if representative is None:
            if source:
                raise ValueError(f"У отсутствующего штамма найдена аннотация 16S: {row['label']}")
            continue
        matches = [record for record in source if record.id == representative["id"]]
        if len(matches) != 1 or str(matches[0].seq) != representative["sequence"]:
            raise ValueError(f"Исходник не совпал с реестром: {row['label']}")
        record = matches[0]
        description = (f"accession={representative['accession']} locus_tag={representative['locus_tag']} "
                       f"location={representative['location']} length={len(record)} assembly={row['assembly']}")
        selected.append(SeqRecord(record.seq, id=row["label"], description=description))
    return selected, copies


def write_fasta(records, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        SeqIO.write(records, handle, "fasta")


def manifest():
    entries = []
    for path in sorted(ROOT.rglob("*")):
        relative = path.relative_to(ROOT)
        if (not path.is_file() or path.name == "SHA256SUMS.txt"
                or any(part in {".git", "__pycache__", ".venv", "venv", ".cache"} for part in relative.parts)
                or path.suffix in {".pyc", ".part"}):
            continue
        entries.append(hashlib.sha256(path.read_bytes()).hexdigest() + "  " + relative.as_posix())
    with (ROOT / "SHA256SUMS.txt").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(entries) + "\n")


def rebuild():
    selected, copies = build_records()
    write_fasta(selected, MAIN)
    write_fasta(copies, ALL)
    for record in selected:
        write_fasta([record], ROOT / "data/by_strain" / (record.id + ".fasta"))
    manifest()
    print(f"Сохранено: {len(selected)} последовательностей; всех участков: {len(copies)}.")


def verify():
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        if hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Не совпала SHA256: {relative}")
    expected_main, expected_copies = build_records()
    actual = list(SeqIO.parse(MAIN, "fasta"))
    all_actual = list(SeqIO.parse(ALL, "fasta"))
    key = lambda record: record.format("fasta")
    assert list(map(key, expected_main)) == list(map(key, actual)), "Основной FASTA отличается от исходников"
    assert list(map(key, expected_copies)) == list(map(key, all_actual)), "Набор копий отличается от исходников"
    assert len(actual) == 29 and len(all_actual) == 113
    assert len({record.id for record in actual}) == 29
    assert all(set(str(record.seq)) <= set("ACGT") and 1518 <= len(record) <= 1525 for record in actual)
    registry = [row for row in load_registry() if row["representative"]]
    with (ROOT / "sources/selected_16S_regions.gb").open(encoding="utf-8") as handle:
        genbank = list(SeqIO.parse(handle, "genbank"))
    assert len(genbank) == len(actual)
    for row, record, region in zip(registry, actual, genbank):
        assert str(region.seq) == str(record.seq), row["label"]
        assert hashlib.sha256(str(record.seq).encode()).hexdigest() == row["representative"]["sha256"]
        features = [feature for feature in region.features
                    if feature.type == "rRNA" and feature.qualifiers.get("product") == ["16S ribosomal RNA"]]
        assert any(str(feature.extract(region.seq)) == str(record.seq) for feature in features), row["label"]
        source = next(feature for feature in region.features if feature.type == "source")
        assert row["strain"] in source.qualifiers.get("strain", []), row["label"]
        individual = SeqIO.read(ROOT / "data/by_strain" / (record.id + ".fasta"), "fasta")
        assert key(individual) == key(record)
    print("Проверка пройдена: 29 штаммов, 113 участков; FASTA, GenBank, штаммы и контрольные суммы совпадают.")


def download():
    for row in load_registry():
        path = ROOT / "sources" / row["rna_source"].rsplit("/", 1)[1]
        if path.exists() and hashlib.md5(path.read_bytes()).hexdigest() == row["rna_md5"]:
            print(f"Уже сохранён: {path.name}")
            continue
        temporary = path.with_suffix(path.suffix + ".part")
        request = urllib.request.Request(row["rna_source"], headers={"User-Agent": "rhodococcus-16s/1.0"})
        with urllib.request.urlopen(request, timeout=60) as response:
            content = response.read()
        if hashlib.md5(content).hexdigest() != row["rna_md5"]:
            raise ValueError(f"Скачанный источник изменился: {path.name}")
        temporary.write_bytes(content)
        temporary.replace(path)
        print(f"Скачан: {path.name}")
        time.sleep(0.4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["verify", "rebuild", "download"])
    args = parser.parse_args()
    {"verify": verify, "rebuild": rebuild, "download": download}[args.command]()
