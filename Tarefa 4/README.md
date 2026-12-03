# Tarefa 4 — Investigação por Docking Molecular de Inibidores de PqsR (MvfR) em *Pseudomonas aeruginosa*

Estudo computacional desenvolvido para a disciplina de **Bioinformática Geral (BIO12023)** — Biotecnologia, **UFRGS**.

## 1. Contextualização Biológica e Farmacológica

*Pseudomonas aeruginosa* é um patógeno oportunista Gram-negativo de alta relevância clínica devido à multirresistência antimicrobiana e à formação de biofilmes. O regulador transcricional **PqsR** (**MvfR**, UniProt: `Q9I4X3`) coordena o sistema de *quorum sensing* **PQS** (*Pseudomonas Quinolone Signal*) em resposta aos autoindutores **HHQ** e **PQS**, ativando o operon `pqsABCDE` (síntese de piocianina, ramnolipídios, liberação de **eDNA** na matriz do biofilme e formação de células persistentes). O bloqueio competitivo do domínio **LBD** de PqsR configura uma estratégia **antivirulência** ("desarmar sem matar").

| Classe Química | Compostos de Referência | Evidência Experimental | Referência (DOI) |
| :--- | :--- | :--- | :--- |
| **Tiazol-aminopiridinas** | **`XBH`** (`PDB 7QAV`) | Antagonista competitivo não-covalente do LBD de PqsR | Abdelsamie *et al.*, 2024 (`10.2139/ssrn.4789988`) |
| **Benzamida-benzimidazóis** | **`M64`** (`CZG`, `PDB 6B8A`) | Antagonista competitivo; reduz HHQ/PQS, piocianina e células persistentes *in vivo* | Starkey *et al.*, 2014 (`10.1371/journal.ppat.1004321`); Kitao *et al.*, 2018 (`10.1128/mBio.02158-17`) |
| **Quinazolinonas** | **`3-NH₂-7Cl-C9-QZN`** (`PDB 4JVI`) | Antagonista bioisostérico de HHQ/PQS; inibe repórter `pqsA` | Ilangovan *et al.*, 2013 (`10.1371/journal.ppat.1003508`) |
| **Análogos 6-substituídos de HHQ** | `6-NO₂-HHQ`, `6-CF₃-HHQ` | Antagonistas *in vitro*, porém convertidos em agonistas *in vivo* via C3-hidroxilação por PqsH | Lu *et al.*, 2012/2014 (HIPS Saarbrücken) |

## 2. Validação da Estrutura (`PDB 7QAV`) e Metodologia

- **Estrutura:** `PDB 7QAV` (Cadeia A, resolução **2,65 Å**), livre de íons aditivos de cristalização, co-cristalizada com o inibidor não-covalente **`XBH`** (`TORSDOF 6`).
- **Preparação (`scripts/01_prepare_structures.sh`):** Reconstrução de cadeias laterais e protonação (pH 7,4) via **PDBFixer** + **RDKit**; arquivos `.pdbqt` gerados no **Meeko 0.8.0** (*grid box* $20 \times 20 \times 20\text{ Å}$ centrada em `-34.782, -25.987, 2.779`).
- **Redocking (`scripts/02_run_docking.sh`):** 5 repetições independentes no **AutoDock Vina 1.2.7** (`--exhaustiveness 32`, `--num_modes 10`) para 5 condições (`vina` vs. `vinardo`, ligante rígido vs. flexível e receptor com **`Tyr258`** flexível).
- **RMSD (`scripts/03_analyze_results.py`):** Calculado *in-place* considerando átomos pesados e simetria molecular via **spyrmsd**.

## 3. Resultados Consolidados

| Condição | Energia Top 1 (kcal/mol) | RMSD Top 1 (Å) | Menor RMSD Médio (Å) | Menor RMSD Absoluto (Å) | Melhor RMSD no Top 1 | Sucesso $\le 2{,}0\text{ Å}$ (Top 1 / Top 5 / Top 10) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Vina \| Lig. Rígido** | $-10{,}63 \pm 0{,}01$ | $0{,}61 \pm 0{,}01$ | $0{,}61 \pm 0{,}01$ | $0{,}60$ | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vina \| Lig. Flexível** | $-9{,}85 \pm 0{,}01$ | $1{,}47 \pm 0{,}02$ | $1{,}22 \pm 0{,}23$ | $0{,}94$ | `2/5` | `5/5 \| 5/5 \| 5/5` |
| **Vinardo \| Lig. Rígido** | $-6{,}99 \pm 0{,}01$ | $0{,}66 \pm 0{,}00$ | $0{,}66 \pm 0{,}00$ | $0{,}66$ | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vinardo \| Lig. Flexível** | $-8{,}34 \pm 0{,}02$ | $1{,}39 \pm 0{,}04$ | $1{,}39 \pm 0{,}04$ | $1{,}35$ | `5/5` | `5/5 \| 5/5 \| 5/5` |
| **Vina \| Lig. Flex + Tyr258 Flex** | $-9{,}80 \pm 0{,}01$ | $1{,}47 \pm 0{,}01$ | $1{,}46 \pm 0{,}01$ | $1{,}44$ | `4/5` | `5/5 \| 5/5 \| 5/5` |
