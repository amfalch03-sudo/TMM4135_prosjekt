# TMM4135 prosjektoppgave

Prosjektoppgave i TMM4135 Dimensjonering basert på elementmetoden, NTNU 2026.

- **Del 1:** Implementering av skiveelementer (T3, T6, Q4 og Q9) i Python, testing og konvergensstudie på en utkrager.
- **Del 2:** FE-analyse av konstruksjonsdeler i Abaqus: løftekrok DIN 7540 nr. 25 og medbringerplate i planetgir.

Begge delene skrives i samme rapport, [`del1/rapport/main.pdf`](del1/rapport/main.pdf).

## Struktur

```
del1/
  del1_kilder/
    TMM4135_implementeringsprosjekt_2026_v1.pdf   oppgavetekst del 1
    ParaView_TMM4135.pdf                          veiledning for ParaView
    Project_start_with_TODO/                      Python-koden (se under)
  figurer/          figurer til rapporten (ParaView, konvergens, krok)
  resultater/       konvergens.csv og konvergens.md fra konvergensstudien
  rapport/          LaTeX-rapporten (main.tex med ett avsnitt per fil)
del2/
  del2_kilder/      oppgavetekst del 2 og hjelpedokumenter for Abaqus
KrokSimulering/     Abaqus-filer for løftekroken
```

### Python-koden (`del1/del1_kilder/Project_start_with_TODO/`)

| Fil | Innhold |
|---|---|
| `triangles_with_TODO.py` | T3- og T6-elementene |
| `quads_with_TODO.py` | Q4- og Q9-elementene |
| `fem_models.py`, `fem_utilities.py` | Modell, montering og likningsløser (utlevert) |
| `Cantilever_FEM_main.py` | Utkrageren; velg element med `numElementNodes` (3, 4, 6 eller 9) |
| `Konvergensstudie.py` | Kjører alle elementene på fire nett og skriver tabeller og figur |
| `Test_6node_triangle.py`, `Test_4node_quad.py`, `Test_9node_quad.py` | Stivlegemebevegelser, konstant tøyning og konsistent last |

## Kjøre koden

Krever Python 3 med `numpy`, `matplotlib`, `meshio` og `pyyaml`:

```bash
pip install numpy matplotlib meshio pyyaml
cd del1/del1_kilder/Project_start_with_TODO

python3 Test_9node_quad.py        # elementtest
python3 Cantilever_FEM_main.py    # utkrager, skriver Results.vtu til ParaView
python3 Konvergensstudie.py       # oppdaterer del1/resultater/ og del1/figurer/konvergens.png
```

`Results.vtu` åpnes i ParaView. Se `del1/del1_kilder/ParaView_TMM4135.pdf` for oppsettet (Warp By Vector, farge etter `stress` X/Y/Z = σx/σy/τxy).

## Bygge rapporten

Rapporten bruker `biblatex` med `biber`. Fra `del1/rapport/`:

```bash
pdflatex main && biber main && pdflatex main && pdflatex main
```

Uten endringer i referansene holder det med `pdflatex main` to ganger. Kodevedlegget leser Python-filene direkte fra kildemappa, så det er alltid i takt med koden. Bygg PDF-en på nytt og commit `main.pdf` når rapporten endres.

Med BasicTeX på macOS mangler noen pakker. De kan installeres uten sudo:

```bash
tlmgr init-usertree
tlmgr --usermode install siunitx biblatex biblatex-ieee babel-norsk booktabs float caption csquotes logreq translations
brew install biber
```

## Arbeidsflyt

Arbeid gjøres i egne grener (for eksempel `3noders`, `4_noders`) og flettes inn i `main` med pull request.
