# Сбор данных о 16S рРНК: Rhodococcus

Дата обращения к NCBI: **18 декабря 2026 года**. Исходный список: 30 уникальных штаммов с тепловой карты `anim-30-genomes-10-may.pdf`. Повторяющиеся подписи двух осей учтены один раз.

**Результат: 29 из 30 штаммов.** Для каждого найденного штамма сохранён один аннотированный ген 16S рРНК длиной 1518–1525 нуклеотидов. Для **Rhodococcus qingshengii VKM Ac-2784D** последовательность 16S в проверенных записях NCBI не найдена.

## Файлы для дальнейшей работы

- `data/Rhodococcus_16S_29_strains.fasta` — основной набор: одна последовательность на штамм. Этот файл можно открыть в UGENE или другой программе для дальнейшего выравнивания.
- `data/by_strain/` — те же 29 последовательностей в отдельных FASTA-файлах.
- `data/Rhodococcus_16S_all_annotated_copies.fasta` — все 113 аннотированных участка 16S из выбранных сборок, включая 13 частичных. Этот дополнительный набор сохраняет разные копии генов; короткие фрагменты помечены `partial=true`.
- `metadata/registry.json` — источники, accession с версиями, сборки, координаты, цепь, locus_tag и контрольные суммы каждой выбранной последовательности.
- `metadata/verification.json` — результаты независимого сопоставления выбранных последовательностей с участками GenBank.
- `sources/` — исходные файлы аннотированных РНК NCBI, их контрольные суммы, записи GenBank для выбранных участков и материалы проверки отсутствующего штамма.
- `SHA256SUMS.txt` — контрольные суммы файлов набора.

## Как выполнялся поиск и выбор

1. Поиск NCBI Nucleotide по роду и обозначению штамма с фильтром `biomol_rrna[PROP]` и термином 16S; затем дополнительный поиск 16S без ограничения типа молекулы. У ряда отдельных генов 16S тип молекулы — genomic DNA, поэтому один фильтр rRNA пропускает такие записи. Запросы и ответы сохранены в `sources/search_log.json`.
2. Поиск сборок NCBI Assembly с проверкой поля `strain`. Совпадения в библиографии и частичные совпадения обозначений не считались подтверждением. Для новой полной сборки DK17 дополнительно проверен BioSample [SAMN33169483](https://www.ncbi.nlm.nih.gov/biosample/SAMN33169483), где прямо указан `strain=DK17`.
3. Из файлов NCBI `rna_from_genomic.fna.gz` отобраны признаки с `product=16S ribosomal RNA` и `gbkey=rRNA`. Сами файлы сверены с опубликованными NCBI MD5. Для выбранных штаммов использованы наиболее полные подходящие сборки; у 3D взята более новая полная GenBank-сборка GCA_012971805.2 вместо старой фрагментированной RefSeq-сборки.
4. В основной FASTA включена наиболее длинная копия без пометок частичности и неоднозначных оснований. При равной длине выбор определён порядком locus_tag. Это конкретная аннотированная копия гена, а не консенсус разных копий. Остальные копии сохранены в дополнительном файле.
5. Для каждой из 29 выбранных последовательностей отдельно загружен соответствующий участок GenBank. Проверены точное совпадение последовательности, признак 16S rRNA и поле `strain`. Все 29 проверок пройдены.

FASTA содержит нуклеотидные последовательности генов 16S с алфавитом A/C/G/T. Они ориентированы в направлении гена 5′→3′; для признаков `complement(...)` использована обратная комплементарная последовательность. В заголовках сохранены исходные обозначения с рисунка, accession, locus_tag, координаты и номер сборки. Координаты ниже — исходные координаты NCBI, с единицы, обе границы включены.

## Для какого штамма последовательность не найдена

**Rhodococcus qingshengii VKM Ac-2784D.** Расширенный поиск по вариантам `Ac-2784D`, `Ac-2784`, `2784D`, `VKM Ac 2784D` вернул только хромосомные записи [CP064920.1](https://www.ncbi.nlm.nih.gov/nuccore/CP064920.1) и [NZ_CP064920.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP064920.1). В аннотации исходной GenBank-записи CP064920.1 присутствуют три гена **5S** рРНК; признаков **16S** рРНК нет. В файле аннотированных РНК сборки [GCF_015678935.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_015678935.1/) 16S также отсутствует. Это результат поиска доступной записи и аннотации, а не утверждение об отсутствии гена у бактерии.

В [публикации Марковой и соавторов, 2023, раздел Materials and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10266561/) сообщается, что последовательность 16S для этого штамма собирали из исходных данных секвенирования программой MATAM. Для текущего набора такая повторная сборка не выполнялась. В основном FASTA этот штамм пропущен.

## Реестр 30 штаммов

Названия в первом столбце соответствуют заданию. Современное название NCBI приведено отдельно; изменение названия вида не заменяет проверку штамма. Число участков относится к аннотации конкретной сборки и может включать обрывки копий.

| № | Штамм по заданию | Вид/таксон в NCBI | Участок NCBI | Координаты исходного гена | Длина, нт | Аннотированных участков 16S |
|---:|---|---|---|---|---:|---:|
| 1 | Rhodococcus rhodochrous ATCC 17895 | Rhodococcus erythropolis | [NZ_ASJJ01000138.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_ASJJ01000138.1?report=genbank&from=275&to=1792) | `275..1792` | 1518 | 1 |
| 2 | Rhodococcus erythropolis PR4 | Rhodococcus erythropolis | [NC_012490.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012490.1?report=genbank&from=572193&to=573710) | `572193..573710` | 1518 | 5 |
| 3 | Rhodococcus erythropolis FUR100 | Rhodococcus erythropolis | [NZ_JAECSB010000094.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_JAECSB010000094.1?report=genbank&from=3195&to=4712) | `complement(3195..4712)` | 1518 | 1 |
| 4 | Rhodococcus qingshengii VT6 | Rhodococcus qingshengii | [NZ_CP088906.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP088906.1?report=genbank&from=2282836&to=2284356) | `complement(2282836..2284356)` | 1521 | 5 |
| 5 | Rhodococcus sp. BH4 | Rhodococcus sp. BH4 | [NZ_CP014941.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP014941.1?report=genbank&from=569643&to=571160) | `569643..571160` | 1518 | 5 |
| 6 | Rhodococcus qingshengii VER34 | Rhodococcus qingshengii | [NZ_CP085042.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP085042.1?report=genbank&from=618809&to=620326) | `618809..620326` | 1518 | 1 |
| 7 | **Rhodococcus qingshengii VKM Ac-2784D** | Rhodococcus qingshengii | **16S не найдена** | — | — | 0 |
| 8 | Rhodococcus qingshengii djl-6 | Rhodococcus qingshengii | [NZ_CP096563.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP096563.1?report=genbank&from=582406&to=583923) | `582406..583923` | 1518 | 6 |
| 9 | Rhodococcus sp. NCIMB 12038 | Rhodococcus sp. NCIMB 12038 | [NZ_NHML01000011.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_NHML01000011.1?report=genbank&from=291192&to=292710) | `291192..292710` | 1519 | 3 |
| 10 | Rhodococcus sp. USK10 | Rhodococcus sp. USK10 | [NZ_CP076048.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP076048.1?report=genbank&from=962985&to=964503) | `complement(962985..964503)` | 1519 | 4 |
| 11 | Rhodococcus opacus PD630 | Rhodococcus opacus | [NZ_CP080954.2](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP080954.2?report=genbank&from=289598&to=291116) | `289598..291116` | 1519 | 4 |
| 12 | Rhodococcus sp. WB9 | Rhodococcus sp. WB9 | [NZ_CP041769.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP041769.1?report=genbank&from=391519&to=393037) | `391519..393037` | 1519 | 4 |
| 13 | Rhodococcus opacus 3D | Rhodococcus opacus | [CP128998.1](https://www.ncbi.nlm.nih.gov/nuccore/CP128998.1?report=genbank&from=4602064&to=4603587) | `4602064..4603587` | 1524 | 4 |
| 14 | Rhodococcus opacus S8 | Rhodococcus opacus | [NZ_CP093380.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP093380.1?report=genbank&from=7192010&to=7193534) | `7192010..7193534` | 1525 | 4 |
| 15 | Rhodococcus opacus R7 | Rhodococcus opacus | [NZ_CP008947.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP008947.1?report=genbank&from=4790653&to=4792171) | `complement(4790653..4792171)` | 1519 | 1 |
| 16 | Rhodococcus jostii RHA1 | Rhodococcus jostii | [NC_008268.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_008268.1?report=genbank&from=1001497&to=1003014) | `complement(1001497..1003014)` | 1518 | 4 |
| 17 | Rhodococcus sp. DK17 | Rhodococcus aromaticivorans | [NZ_CP118326.2](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP118326.2?report=genbank&from=1043384&to=1044901) | `complement(1043384..1044901)` | 1518 | 4 |
| 18 | Rhodococcus sp. BCP1 | Rhodococcus aetherivorans | [NZ_CM002177.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CM002177.1?report=genbank&from=2420621&to=2422140) | `complement(2420621..2422140)` | 1520 | 2 |
| 19 | Rhodococcus ruber YC-YT1 | Rhodococcus ruber | [NZ_CP023714.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP023714.1?report=genbank&from=548400&to=549922) | `548400..549922` | 1523 | 4 |
| 20 | Rhodococcus sp. P14 | Rhodococcus ruber | [NZ_CP024315.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP024315.1?report=genbank&from=880500&to=882022) | `complement(880500..882022)` | 1523 | 4 |
| 21 | Rhodococcus ruber R1 | Rhodococcus ruber | [NZ_CP038030.2](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP038030.2?report=genbank&from=332341&to=333863) | `332341..333863` | 1523 | 4 |
| 22 | Rhodococcus sp. Q1 | Rhodococcus sp. Q1 | [NZ_SDMJ01000019.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_SDMJ01000019.1?report=genbank&from=3621&to=5142) | `complement(3621..5142)` | 1522 | 1 |
| 23 | Rhodococcus rhodochrous ATCC BAA870 | Rhodococcus rhodochrous | [NZ_CP032675.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP032675.1?report=genbank&from=682506&to=684027) | `complement(682506..684027)` | 1522 | 4 |
| 24 | Rhodococcus pyridinivorans 5Ap | Rhodococcus pyridinivorans | [NZ_CP063450.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP063450.1?report=genbank&from=281723&to=283244) | `281723..283244` | 1522 | 4 |
| 25 | Rhodococcus pyridinivorans B403 | Rhodococcus pyridinivorans | [NZ_CP066853.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP066853.1?report=genbank&from=255055&to=256576) | `255055..256576` | 1522 | 4 |
| 26 | Rhodococcus hoagii WY | Rhodococcus (subgen. Prescottella) equi | [NZ_CP041647.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP041647.1?report=genbank&from=922206&to=923724) | `922206..923724` | 1519 | 5 |
| 27 | Rhodococcus hoagii P2117036 | Rhodococcus (subgen. Prescottella) equi | [NZ_CP093553.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP093553.1?report=genbank&from=239217&to=240735) | `239217..240735` | 1519 | 5 |
| 28 | Rhodococcus sp. Eu-32 | Rhodococcus sp. Eu-32 | [NZ_QGNK01000043.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_QGNK01000043.1?report=genbank&from=8&to=1525) | `8..1525` | 1518 | 12 |
| 29 | Rhodococcus sp. WAY2 | Rhodococcus sp. WAY2 | [NZ_CP046572.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP046572.1?report=genbank&from=721940&to=723457) | `721940..723457` | 1518 | 4 |
| 30 | Rhodococcus sp. S2-17 | Rhodococcus oxybenzonivorans | [NZ_CP021354.1](https://www.ncbi.nlm.nih.gov/nuccore/NZ_CP021354.1?report=genbank&from=2774117&to=2775636) | `2774117..2775636` | 1520 | 4 |

## Перед построением филогенетического дерева

Основной набор пока не выровнен. Среди 29 записей — **20 различных последовательностей**: одинаковые последовательности разных штаммов сохранены как отдельные записи. У части штаммов отличаются и копии 16S внутри одной сборки; дополнительный FASTA позволяет это проверить. Следующий этап — множественное выравнивание, проверка общего гомологичного участка и обрезка плохо выровненных концов. Эти данные сами по себе не гарантируют различения близких видов и штаммов.

Вводная статья из задания: [«Как вырастить филогенетический лес?»](https://pcr.news/stati/kak-vyrastit-filogeneticheskiy-les/).
