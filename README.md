# 16S рРНК штаммов Rhodococcus

Учебный набор последовательностей генов 16S рРНК из NCBI для 30 штаммов Rhodococcus.

Получены **29 последовательностей** длиной **1518–1525 нуклеотидов**, по одной на штамм. Каждая проверена по аннотации и последовательности GenBank.

Построено [филогенетическое дерево в MEGA](phylogeny/): Maximum Likelihood, TN93+G, 1000 бутстреп-повторов, 1484 позиции. Внешняя группа — Nocardia asteroides DSM 43757. Доступны [рисунок PDF](phylogeny/figures/Rhodococcus_16S_ML.pdf), [дерево Newick](phylogeny/results/ML_rooted_named.nwk) и [выравнивание MEGA](phylogeny/alignment/30_sequences_trimmed.meg).

**Не найдена 16S для Rhodococcus qingshengii VKM Ac-2784D:** отдельная запись не обнаружена, а в аннотации доступного генома [CP064920.1](https://www.ncbi.nlm.nih.gov/nuccore/CP064920.1) есть только три гена 5S рРНК.

- [Основной FASTA: 29 штаммов](data/Rhodococcus_16S_29_strains.fasta) — для дальнейшего выравнивания, например в UGENE.
- [Отдельные FASTA по штаммам](data/by_strain/).
- [Все 113 аннотированных участков 16S](data/Rhodococcus_16S_all_annotated_copies.fasta) — дополнительный набор, включая 13 частичных фрагментов.
- [Таблица всех 30 штаммов и методика](docs/results.md).
- [Реестр источников и координат](metadata/registry.json), [результаты проверок](metadata/verification.json).

Среди основных 29 записей — 20 разных последовательностей. Совпадающие последовательности разных штаммов сохранены отдельно. В основной набор выбрана наиболее длинная аннотированная копия без пометок частичности и неоднозначных оснований.

## Структура

`data/` — FASTA; `metadata/` — штаммы, accession, координаты и проверки; `sources/` — исходные файлы NCBI и журнал поиска; `docs/` — подробные результаты; `phylogeny/` — дерево, выравнивание и настройки MEGA; `scripts/` — повторная сборка набора, анализ и проверка.

## Проверка и повторная сборка

Нужен Python 3.10 или новее. Из корня репозитория:

```bash
python -m pip install -r requirements.txt
python scripts/dataset.py verify
python scripts/dataset.py rebuild
```

Проверка и повторная сборка работают без сети по сохранённым источникам. Для повторного скачивания тех же исходных файлов РНК из NCBI: `python scripts/dataset.py download`. Версии сборок и координаты зафиксированы в реестре; новый поиск по базе этот скрипт не выполняет.

Источники: [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/), [публикация о VKM Ac-2784D](https://pmc.ncbi.nlm.nih.gov/articles/PMC10266561/). Вводная статья: [«Как вырастить филогенетический лес?»](https://pcr.news/stati/kak-vyrastit-filogeneticheskiy-les/).
