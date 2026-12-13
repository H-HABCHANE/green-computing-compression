# Green Computing : énergie d'algorithmes d'algèbre linéaire sur matrices compressées (zfp, SZ3)

Projet de M2 CHPS. On mesure avec PowerJoular (compteurs RAPL) l'énergie de trois
noyaux denses en O(n³) : produit de matrices, Gauss avec pivot partiel et Cholesky.
Trois variantes du produit (naïve ijk, ikj, par blocs) sont aussi comparées.
Ils sont appliqués à des blocs n×n (n = 64, 128, 256, 512) de données climatiques
SDRBench (CESM-ATM), bruts ou compressés avec perte par zfp ou SZ3.

Le rapport complet est dans [`report/main.pdf`](report/main.pdf).

## Contenu

| Dossier | Contenu |
|---|---|
| `src/`, `include/` | noyaux C11, lecteur SDRBench, interface zfp/SZ3 (`codec.c`), programme de mesure `gcbench` |
| `tests/` | tests unitaires (418 vérifications) |
| `scripts/` | campagne de mesure (`run_experiments.sh`), qualité (`run_quality.sh`), analyse et figures (Python) |
| `config/` | configurations de la campagne complète, du pilote et de la campagne des variantes du produit (`matmul_optim.conf`) |
| `results/measurements/` | campagnes : traces brutes de PowerJoular, `runs.csv`, résumés énergétiques |
| `results/csv/` | métriques de qualité (taux de compression, erreurs) |
| `report/` | rapport LaTeX, figures et tableaux générés |
| `docs/figures/` | figures principales en PNG, affichées dans ce README |
| `data/PROVENANCE.md` | origine des données et vérifications |

Les données SDRBench (3,3 Go) et les sources de SZ3 ne sont pas versionnées.

## Reproduire

Dépendances (Ubuntu) : `gcc`, `make`, `cmake`, `libzfp-dev` (zfp 1.0.1), `libzstd-dev`,
`powerjoular`, Python 3 avec `matplotlib`, et pour le rapport `latexmk`, `biber`, `texlive-science`.

```bash
# 1. SZ3 v3.4.0, compilé localement dans third_party/install
git clone https://github.com/szcompressor/SZ3.git third_party/SZ3
git -C third_party/SZ3 checkout v3.4.0
cmake -S third_party/SZ3 -B third_party/SZ3/build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX="$PWD/third_party/install"
cmake --build third_party/SZ3/build -j && cmake --install third_party/SZ3/build

# 2. Données : télécharger et extraire l'archive CESM-ATM 1800x3600 (voir data/PROVENANCE.md)
#    dans data/extracted/1800x3600/

# 3. Compilation et tests
make && make test

# 4. Mesures (sur secteur ; sudo demandé pour RAPL)
scripts/run_quality.sh
scripts/run_experiments.sh -c config/campaign.conf
scripts/run_experiments.sh -c config/matmul_optim.conf   # variantes du produit

# 5. Analyse, figures, rapport
python3 scripts/analyze_energy.py results/measurements/campaign_<date>
python3 scripts/make_quality_tables.py
python3 scripts/make_plots.py results/measurements/campaign_<date>
python3 scripts/analyze_energy.py results/measurements/campaign_<date_optim>
python3 scripts/make_plots_optim.py results/measurements/campaign_<date_optim>
cd report && latexmk -pdf main.tex
```

## Principaux résultats

- L'énergie du calcul est la même sur données brutes et décompressées. Le codec
  ajoute un coût en O(n²), qui ne compte relativement plus beaucoup quand n augmente
  (Gauss avec SZ3 : +340 % à n = 64, +19 % à n = 512).
- À borne d'erreur égale (r = 10⁻⁴), SZ3 consomme 2 fois moins d'énergie que zfp et
  compresse 5 fois plus, mais zfp donne un résultat environ 5 fois plus précis.
- La compression n'est rentable énergétiquement que par les octets qu'elle évite de
  stocker ou de transférer : il faut que ce coût dépasse 34 à 198 nJ par octet économisé.
- Optimiser le noyau pèse plus que la compression : l'ordre de boucles ikj divise
  l'énergie du produit par 3,2 à n = 512 (3,2 nJ/flop au lieu de 10). Le découpage en
  blocs (T = 64) ne gagne que 1,8 : les matrices tiennent encore dans le cache L3.

## Graphes

Toutes les valeurs sont mesurées (moyenne et écart-type sur 10 runs, PowerJoular/RAPL,
énergie nette après soustraction du repos). Les versions PDF et les autres figures sont
dans [`report/figures/`](report/figures/) ; les commentaires sont au chapitre 8 du rapport.

**Énergie d'une utilisation en fonction de n** (brut : calcul seul ; zfp et SZ3 :
compression + décompression + calcul, r = 10⁻⁴)

![Énergie totale en fonction de n](docs/figures/energy_total_vs_n.png)

**Part de la compression et de la décompression**, rapportée à l'énergie du calcul brut

![Décomposition de l'énergie](docs/figures/energy_breakdown_relative.png)

**Temps d'exécution (en haut) et erreur sur le résultat (en bas) en fonction de n**

![Temps et qualité numérique en fonction de n](docs/figures/time_quality_vs_n.png)

**Compromis énergie – précision** à n = 512, pour les trois bornes d'erreur

![Compromis énergie précision](docs/figures/tradeoff_n512.png)

**Produit de matrices : naïf (ijk), ikj et par blocs**

![Variantes du produit de matrices](docs/figures/matmul_optim.png)
