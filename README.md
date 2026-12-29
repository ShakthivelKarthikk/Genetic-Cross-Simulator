# Genetic Cross Worksheet (CIE A-Level Biology 9700)

A revision tool that works through genetic crosses in mark-scheme order, with a separate chi-squared (χ²) calculator. It is a single HTML file with no libraries, server or sign-in.

## Features

- Monohybrid and dihybrid crosses, autosomal or sex-linked
- Codominance and multiple alleles (such as ABO blood groups)
- Epistasis (9:3:4, 12:3:1, 9:7, 15:1 and 13:3)
- Autosomal linkage, with optional recombination
- Interactive Punnett square
- χ² test with working, critical value, p-value and conclusion

## Run the app

Open `index.html` in a web browser.

## How to use

### Crosses tab

1. Choose a **Cross type**, **Inheritance** and **Generation**.
2. Edit the allele letters and phenotype names.
3. Type both parent genotypes. The worked answer updates as you type.

The answer shows parent phenotypes, parent genotypes, gametes, Punnett square, offspring genotypes, offspring phenotypes and phenotypic ratio.

Select a Punnett box (click it, or Tab to it and press Enter) to trace its gametes. Select a phenotype to highlight its boxes.

### How to type genotypes

| Cross | Example | Notes |
|---|---|---|
| Monohybrid | `Tt` | Capital letter is dominant |
| Dihybrid | `TtPp` | Keep the genes in order |
| Sex-linked | `XBXb`, `XBY` | Y carries no allele |
| Sex-linked dihybrid | `XBXb Gg` | Gene 1 is X-linked, gene 2 is autosomal |
| Codominance | `R/W` | Sex-linked male: `R/Y` |
| Multiple alleles | `A/o` | Sex-linked male: `A/Y` |
| Epistasis | `AaBb` | Choose the type of epistasis first |
| Linkage | `GN/gn` | Each side of `/` is one chromosome |

- **Multiple alleles:** you can use 3 to 5 alleles. A higher dominance number masks a lower one, and equal numbers are codominant.
- **Linkage:** complete linkage (no crossing over) is the default. Tick **Include recombinant %** and enter 0 to 50, with at most one decimal place.
- **Sex-linked:** you need one female and one male parent. Epistasis and linkage are autosomal only.

### Chi-Squared (χ²) tab

1. Choose whether the expected column holds a **ratio** or **expected counts**.
2. Enter a name, observed count and expected value for each class (2 to 11 classes). **Import from current cross** fills in the names and ratio for you.
3. Read the working and conclusion underneath. The test uses p = 0.05.

Use real counts for observed values, not percentages. Expected counts must add up to the observed total. The test is unreliable if any expected count is below 5.

For linkage crosses, the import assumes independent assortment (the usual null hypothesis). Use **Import linkage model instead** to test against your linkage ratio.

### Printing

Use your browser's print command (Ctrl+P, or Cmd+P on a Mac). It prints the answer on the open tab without the input boxes.

## Run the tests

You need Python 3 and an internet connection for the first setup. Keep `test_app.py` in the same folder as `index.html`.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install playwright
playwright install chromium
python test_app.py
```

On macOS or Linux, use `python3` if `python` is not found. On Linux, if Chromium fails to start, run `playwright install --with-deps chromium`.

Each check prints `PASS` or `FAIL`, and a successful run ends with `0 failed`.

The tests cover:

- every cross type against a separate brute-force count
- ratio values and their order
- χ² calculations and invalid inputs
- superscript and subscript display, mode switching and phone width
- print colours in dark mode

## Host on GitHub Pages

1. Upload `index.html`, `README.md` and `test_app.py` to a public repository.
2. Open **Settings → Pages**.
3. Under **Build and deployment**, choose **Deploy from a branch**.
4. Select `main` and `/ (root)`, then click **Save**.

The site appears at `https://YOUR-USERNAME.github.io/REPOSITORY-NAME/`, which can take up to 10 minutes.

## Limitations

- A dihybrid cross cannot include a codominant gene or two X-linked genes.
- The generation setting changes the F₁/F₂ labels only. It does not breed the offspring for you.
- This is an unofficial study aid and is not affiliated with Cambridge International. Check important answers against your syllabus and mark schemes.
