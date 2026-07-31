# Analiza wariantów genetycznych SARS-CoV-2 z wykorzystaniem systemów zarządzania przepływem pracy
Poniższa dokumentacja dotyczy implementacji kompleksowego potoku analitycznego w systemie Snakemake i Nextflow. Projekt ma na celu identyfikację mutacji w genomie wirusa SARS-CoV-2 na podstawie danych z sekwencjonowania (Biosample SAMN33344176).
## Snakemake
### Struktura katalogów i plików w folderze Snakemake
``` text
├── Snakefile                 # Główny skrypt przepływu pracy Snakemake
├── config.yaml               # Plik konfiguracyjny z parametrami
├── envs/
│   └── environment.yaml      # Plik zawierający listę narzędzi niezbędnych do działania potoku
├── data/                     # Dane wejściowe i pośrednie
│   ├── raw/                  # Pobrane surowe odczyty (pliki .fastq.gz)
│   ├── trimmed/              # Odczyty po przycięciu i filtracji jakościowej
│   └── reference/            # Pobrany genom referencyjny oraz jego indeksy
├── results/                  # Wyniki analiz
│   ├── qc/                   # Raporty z kontroli jakości (FastQC, fastp)
│   ├── mapping/              # Dopasowania odczytów (pliki BAM oraz indeksy BAI)
│   ├── coverage/             # Statystyki pokrycia genomu (plik TXT)
│   └── variants/             # Wykryte warianty genetyczne (plik VCF)
├── dag.png                   # Graf skierowany (DAG) wizualizujący potok
└── report.html               # Interaktywny raport z wykonania wygenerowany przez Snakemake
```
### Opis plików konfiguracyjnych i wejściowych
Zarządzanie środowiskiem oraz parametrami analizy jest całkowicie wydzielone od kodu logicznego, co zapewnia skalowalność i powtarzalność.
#### Pliki konfiguracyjne
`config.yaml` Jest to główny plik konfiguracyjny potoku. Przechowuje:
  - zdefiniowane numery próbek (np. SRR23609083 odpowiadające Biosample SAMN33344176),
  - link do pobrania genomu referencyjnego z bazy Ensembl,
  - przydział zasobów obliczeniowych (np. liczba wątków przydzielona do procesów mapowania i przycinania). 

`envs/environment.yaml` Plik jest odpowiedzialny za tworzenie środowiska analizy. Zawiera:
- listę niezbędnych kanałów (conda-forge, bioconda),
- listę narzędzi (SRA-tools, FastQC, fastp, BWA, Samtools, Bcftools), które są instalowane automatycznie przed rozpoczęciem analizy.
#### Dane wejściowe
Jako wejście potok traktuje informacje zapisane w pliku config.yaml, na podstawie których samodzielnie pobiera:
- Genom referencyjny: SARS-CoV-2 Wuhan-Hu-1.
- Dane sekwencjonowania: Surowe odczyty FASTQ powiązane z numerem SRA analizowanej próbki, pobierane z bazy NCBI za pomocą narzędzia fastq-dump z pakietu SRA-tools.
### Opis plików wyjściowych
Potok generuje zbiór plików wynikowych zgrupowanych w dedykowanych folderach wewnątrz katalogu results/:
- Raporty kontroli jakości (results/qc/):
  - Pliki .html z programu FastQC do oceny jakości surowych danych.
  - Pliki .html z programu fastp dokumentujące proces usuwania sekwencji adaptorowych, ukazując jakość odczytów "przed" i "po" filtrowaniu.
- Dopasowania do genomu (results/mapping/):
  - Plik .sorted.bam (zindeksowany przez .bam.bai) to w posortowany plik binarny zawierający odczyty próbki zmapowane do referencyjnego genomu wirusa. Służy do analiz numerycznych oraz wizualizacji.
- Pokrycie genomu (results/coverage/):
  - Plik _coverage.txt to tabela wygenerowana przez narzędzie samtools coverage, informująca o tym, jaki procent referencji został pokryty sekwencją oraz jaka była średnia głębokość (depth) odczytów.
- Wykryte warianty (results/variants/):
  - Wynik analizy w postaci pliku .vcf zidentyfikowany przez pakiet bcftools. Przechowuje listę wszystkich mutacji (np. zamian nukleotydów, insercji, delecji), którymi badany szczep wirusa różni się od wariantu z Wuhan.
### Wykonanie analizy
Aby uruchomić pełen proces należy w głównym katalogu projektu w terminalu wykonać poniższą komendę: \
`snakemake --use-conda --conda-frontend conda --cores 4`
- Wyjaśnienie parametrów:
  - `--use-conda` Zleca Snakemake automatyczne tworzenie izolowanych środowisk na podstawie pliku environment.yaml.
  - `--conda-frontend conda` Wymusza zastosowanie natywnego klienta conda.
  - `--cores x` Określa x liczbę rdzeni procesora, która maksymalnie może być wykorzystana do obliczeń.
Generowanie dokumentacji wizualnej
Po zakończeniu analizy można wygenerować pliki ułatwiające weryfikację poprawności przepływu pracy:
- Wizualizacja grafu zadań (DAG):
  - Tworzy plik graficzny obrazujący przepływ danych pomiędzy procesami. Wymaga zainstalowanego w systemie narzędzia graphviz. \
`snakemake --dag | dot -Tpng > dag.png`
- Raport wykonania:
  - Generuje interaktywny plik HTML ze statystykami dotyczącymi czasu wykonania reguł, wykorzystania zasobów oraz powiązaniami plików: \
`snakemake --report report.html`

## Nextflow
### Struktura katalogów i plików w folderze Nextflow
```text
Nextflow/
├── main.nf                   # Główny skrypt potoku (definicje procesów i workflow)
├── nextflow.config           # Plik konfiguracyjny (parametry, zasoby, środowisko)
├── envs/
│   └── environment.yaml      # Definicja środowiska analitycznego
├── results/                  # Katalog z wynikami 
│   ├── raw/                  # Pobrane surowe odczyty (.fastq.gz)
│   ├── trimmed/              # Odczyty po filtracji jakościowej
│   ├── reference/            # Genom referencyjny z indeksami BWA/Samtools
│   ├── qc/                   # Raporty z kontroli jakości (FastQC, fastp)
│   ├── mapping/              # Dopasowania (zindeksowane pliki .bam)
│   ├── coverage/             # Statystyki pokrycia genomu
│   └── variants/             # Plik .vcf z wykrytymi mutacjami
├── dag.png                   # Schemat grafowy (DAG) wykonania potoku
└── report.html               # Raport wykorzystania zasobów
```

### Pliki konfiguracyjne i wejściowe
`nextflow.config` Służy do separacji logiki od konfiguracji. Zawiera blok params i process. Blok params określa numer SRA, link do genomu referencyjnego oraz nazwe folderu wyjściowego. W bloku process zdefiniowano przydział wątków procesora dla zadań (procesy TRIM_READS i MAP_READS otrzymują 4 rdzenie, reszta działa jednowątkowo).

`Channels` Dane wejściowe w main.nf inicjowane są za pomocą kanałów, które przekazują informacje między procesami, zapewiając asynchroniczne wykonanie.

### Środowisko pracy
Podobnie jak w pierwszej części, projekt wykorzystuje menedżer pakietów Conda. Definicja środowiska (envs/environment.yaml) wskazuje kanały conda-forge oraz bioconda. Nextflow, wsparty dyrektywą conda { enabled = true }, automatycznie izoluje procesy pobierając narzędzia (bwa, samtools, bcftools, fastp, fastqc).

### Opis uruchomienia
Aby uruchomić potok w Nextflow, należy użyć polecenia:

`nextflow run main.nf -with-report report.html -with-dag dag.png`

- Flagi uruchomieniowe:

  - run main.nf: Kompiluje i wykonuje główny przepływ opisany w bloku workflow.

  - with-report report.html: Automatycznie tworzy interaktywny raport HTML z podsumowaniem czasu trwania zadań, użycia pamięci RAM i procesora.

  - with-dag dag.png: Generuje graf skierowany obrazujący przepływ danych pomiędzy procesami.



