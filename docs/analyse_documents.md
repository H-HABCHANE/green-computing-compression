# Analyse des documents et diagnostic initial (étapes 1 à 4)

*Date : 2026-12-13. Rien n'est encore programmé : ce document attend une validation.*

## 1. Inventaire des PDF

| Fichier | Pages | Auteur / origine | Contenu utile au projet |
|---|---|---|---|
| `projet.pdf` | 2 | Cahier des charges | Sujet officiel (voir §2) |
| `1-Green_computing.pdf` | 79 | S. Bouveret (LIG/Ensimag, EcoInfo, 2022) | Contexte : impacts du numérique, ACV, effet rebond, intensité carbone (France ≈ 80 gCO₂/kWh). Watt (puissance) ≠ Wh/J (énergie). |
| `3-Mesure-conso.pdf` | 16 | Cours mesure énergétique | RAPL (package, cores, DRAM, iGPU), P = U·I, **E = P·t**, protocole PowerJoular `-p PID` (§3) |
| `5-Compression-intro.pdf` | 24 | F. Cappello (Argonne) | Pertes vs sans perte, entropie de Shannon, chaîne décorrélation → quantification → codage, **bornes d'erreur absolue / relative**, ratio, bit-rate (BR·CF = 32 ou 64) |
| `6-Compression-techniques.pdf` | 32 | P. Lindstrom (LLNL) | Prédiction de Lorenzo (**utilisée par SZ**), transformées (ZFP), quantification scalaire uniforme (erreur ≤ Δ/2), comparaison SZ / ZFP / TTHRESH |
| `7-Compression-ZFP.pdf` | 31 | P. Lindstrom, SC 2020 | Fonctionnement ZFP (blocs 4^d, virgule flottante par bloc, transformée orthogonale, codage par plans de bits), **3 modes** (rate / precision / accuracy), API C, tableaux compressés C++ (accès aléatoire), installation |
| `tdzfp.pdf` | 4 | TD du cours | Exemple complet API C ZFP (`zfp_field_*`, `zfp_stream_open`, `zfp_stream_set_accuracy`, `zfp_stream_maximum_size`, `stream_open`, `zfp_compress`, `zfp_stream_rewind`, `zfp_decompress`) + **exercice sur SDRBench** (ratio, taille, erreur max, RMSE) |
| `powerjoular1.pdf` | 2 | A. Noureddine (EJCP 2024), Lab 1 | Ligne de base **idle 60 s** (moyenne + écart-type), soustraction de l'idle, ≥ 3 répétitions, modes `-f`, `-p pid`, `-a appName` |
| `powerjoular2.pdf` | 2 | A. Noureddine, Lab 2 | **Boucle de benchmark ≥ 30 s par programme, horodatage début/fin, `sleep 10` entre programmes**, PowerJoular lancé autour du script ; JoularJX (Java, non pertinent ici) |

Aucune mention de SZ dans les supports au-delà du principe (prédiction de Lorenzo / quantification) : son intégration reposera sur la documentation officielle (ajout extérieur au cours, signalé comme tel).

## 2. Exigences du sujet (`projet.pdf`)

1. C : multiplication O(n³) ; Gauss avec **pivot partiel** ; Cholesky.
2. Gauss : A n×n issue de SDRBench, x = (1,…,1)ᵀ, b = A·x, résoudre Ax = b.
3. Cholesky : même procédure, **A symétrique définie positive**.
4. Blocs carrés n×n extraits de SDRBench, n = 64, 128, 256, 512 ; **documenter la provenance**.
5. ZFP et SZ via leur API C ; choisir la stratégie (compression/décompression complète par bloc **ou** opérations sur blocs compressés si l'API le permet) ; documenter les paramètres (borne d'erreur ou taux fixe) et leur justification.
6. PowerJoular sur le processus ; brut / zfp / SZ × n ; ~10 runs → moyenne et écart-type (énergie et temps) ; **conserver les CSV PowerJoular**.
7. Graphiques : énergie vs n, histogrammes des distributions, consommation normalisée par opération ; compromis énergie / performance / dégradation ; comparaison zfp vs SZ ; recommandations.
8. Livrables : code C + scripts + config ; données brutes + scripts Python ; rapport.

## 3. Méthodes du professeur à réutiliser

- **PowerJoular, mode processus** (cours 3) : lancer le programme qui attend (`scanf`), récupérer le PID, `sudo powerjoular -p PID -f fichier.csv -t`, puis déclencher le calcul. Deux fichiers : `fichier.csv` (CPU global) et `fichier.csv-PID` (processus). Colonnes : date, % CPU, puissance (W). **Énergie = Σ des puissances échantillonnées chaque seconde** (E = P·t avec Δt = 1 s).
- **Ligne de base idle** 60 s, moyenne ± écart-type, soustraite aux mesures (Lab 1).
- **Boucles ≥ 30 s + `sleep 10` + horodatage** pour des programmes trop courts pour l'échantillonnage à 1 s (Lab 2).
- **ZFP** : API C du TD, à l'identique, en 2D (`zfp_field_2d`, conseil du cours : ne pas déclarer un 2D en 3D, ne pas transposer nx/ny).
- **Métriques de compression** : ratio, bit-rate, erreur max, RMSE, (NRMSE, PSNR comme dans la sortie de l'outil `zfp`).

## 4. Tableau de correspondance

| Exigence du projet | Cours | TP / TD | Méthode retenue |
|---|---|---|---|
| Contexte Green Computing | 1-Green_computing | — | Chapitre contexte du rapport |
| Mesure énergie du processus | 3-Mesure-conso (RAPL, `-p PID`, E = ΣP·Δt) | powerjoular1 §1.3 | `sudo powerjoular -p PID -f … -c` déclenché par le script |
| Ligne de base | — | powerjoular1 §1.1-1.2 | Idle 60 s avant chaque campagne, soustraction documentée |
| Programmes courts | — | powerjoular2 (boucle ≥ 30 s, sleep 10) | Répétition interne du noyau pendant ≥ ~10–30 s, énergie / itération |
| Compression ZFP | 7-Compression-ZFP | tdzfp | API C du TD, mode *fixed-accuracy* (+ *fixed-rate*) |
| Données SDRBench | 5-Compression-intro | tdzfp (exercice) | Lecteur binaire brut little-endian, extraction de blocs |
| Bornes d'erreur | 5-Compression-intro (abs/rel) | tdzfp | Même borne absolue pour ZFP et SZ (comparaison équitable) |
| Principe de SZ | 6-Compression-techniques (Lorenzo, quantification) | — | **Ajout hors cours** : SZ3, API C, mode ABS |
| Opérations sur blocs compressés | 7-Compression-ZFP (tableaux compressés, accès aléatoire) | — | **Optionnel** : variante ZFP à taux fixe (voir §7) |
| Qualité numérique | 6 (erreur ≤ Δ/2), tdzfp (maxe, RMSE) | tdzfp | max, RMSE, L2 rel., résidu relatif |
| Algorithmes Gauss / Cholesky | — (connaissances M2) | — | **Ajout hors cours** (algèbre linéaire classique) |

## 5. Diagnostic de l'environnement

| Élément | État constaté |
|---|---|
| OS | Ubuntu 26.04.1 LTS, x86_64, noyau 7.0 |
| CPU | Intel Core i5-10310U (Comet Lake, 4 cœurs / 8 threads, 0,4–4,4 GHz) → **RAPL disponible** (`intel-rapl:0` = package-0, + sous-domaines) |
| RAM / disque | 14 Gio (≈ 9,7 disponibles) / **20 Go libres (90 % utilisé)** |
| Alimentation | **Portable sur batterie au moment du diagnostic (AC = 0)** ; gouverneur `powersave`, turbo actif |
| Compilateurs | gcc/g++ 15.2, make 4.4.1, cmake 4.2.3, gdb 17.1 ; valgrind absent |
| Python | 3.14.4 (venv `~/jupyter-env`) : numpy 2.5.4, matplotlib 3.11.2, pandas 3.0.6, scipy 1.18.1 |
| PowerJoular | 1.1.1 installé (`/usr/bin/powerjoular`) ; options `-p`, `-a`, `-f`, `-t`, `-c` (horodatage ms) ; **lecture RAPL réservée à root → sudo requis** |
| ZFP | `libzfp-dev` 1.0.1 (Debian) : `zfp.h` + tableaux compressés C++ ; **pas de `cfp`** (API C des tableaux compressés) |
| SZ | **Absent.** Attention : `libsz2` installé est **SZIP/libaec** (codec HDF), **pas** le compresseur SZ d'Argonne |
| LaTeX | pdflatex/lualatex, bibtex, babel-french, pgfplots, booktabs, fancyhdr, listings, cleveref, hyperref, csquotes ; **absents : latexmk, biber/biblatex, siunitx, algorithm2e/algorithmicx** |
| Réseau | github.com et sdrbench.github.io accessibles |
| sudo | demande un mot de passe (non interactif impossible pour moi) |

## 6. Points scientifiques identifiés avant de coder

1. **Granularité de PowerJoular (1 s)** : une multiplication 64×64 dure ~0,1 ms. Mesurer un seul appel est impossible ; on applique la méthode du Lab 2 : chaque phase (compression, décompression, calcul) est exécutée en boucle pendant une fenêtre fixe (≥ 10–30 s), énergie par itération = E_fenêtre / N_itérations. Les phases sont mesurées **séparément** (une fenêtre chacune).
2. **Mesure « processus » = modèle d'attribution** : PowerJoular répartit la puissance RAPL du package au prorata de l'utilisation CPU du PID. On conservera aussi le fichier global (CPU) et la ligne de base idle.
3. **Conditionnement des blocs SDRBench** : un champ physique lisse est numériquement de faible rang → un bloc brut peut être quasi singulier pour Gauss. On mesurera κ(A) (numpy) et, si nécessaire, on appliquera une transformation documentée et identique pour toutes les configurations.
4. **Construction SPD pour Cholesky** (proposée) : S = (B + Bᵀ)/2 puis A = S + diag(Σⱼ|sᵢⱼ| + δ). A est symétrique à diagonale strictement dominante et positive ⇒ **définie positive (Gershgorin)**, coût O(n²), bien conditionnée. Alternative : A = BᵀB + δI (O(n³), conditionnement κ(B)²). La simple symétrisation ne suffit pas.
5. **Qui compresse-t-on ?** La matrice opérande A (et B pour le produit). b = A·1 est calculé avec A **originale** ; la résolution utilise Ã décompressée : l'écart à x = 1 mesure l'effet de la compression. Ã n'est plus exactement symétrique : Cholesky ne lit que le triangle inférieur (documenté), et la marge de dominance diagonale garantit Ã SPD tant que l'erreur reste petite (vérifié à l'exécution).
6. **Types** : SDRBench fournit surtout du float32 ; calcul en double (conversion documentée), compression des doubles.
7. **Équité ZFP / SZ** : même borne absolue ε = r · (max − min) du bloc, r ∈ {1e-2, 1e-4, 1e-6}.
8. **« Opérations sur données compressées »** : l'API de flux ZFP et SZ ne calculent pas dans le domaine compressé. Seuls les tableaux compressés ZFP (C++) offrent un accès aléatoire avec décompression à la volée par blocs 4×4 et cache ; SZ n'a pas d'équivalent. Ce sera présenté honnêtement comme « stockage compressé + décompression à la volée », jamais comme de l'arithmétique sur données compressées.

## 7. Choix proposés (à valider)

- **Données** : SDRBench **CESM-ATM** (climat, champs 2D 1800×3600 float32 : blocs jusqu'à 512 sans ambiguïté) ; second jeu possible : Hurricane ISABEL (100×500×500) ou NYX (512³) pour vérifier la robustesse. Provenance et URL exactes relevées au téléchargement.
- **SZ** : **SZ3** (version maintenue, dépôt `szcompressor/SZ3`) compilé localement dans `third_party/` (sans sudo), via son API C (`SZ_compress_args` / `SZ_decompress`, mode ABS). Alternative : SZ 2.1 (pur C, plus maintenu).
- **ZFP** : bibliothèque système 1.0.1 (API C du TD) ; pour la variante « blocs compressés », soit en-têtes C++ `zfp::array2d` derrière une petite façade C, soit ZFP recompilé localement avec `BUILD_CFP=ON`.
- **Stratégie principale** : Original / ZFP (compress → decompress → calcul) / SZ (idem), phases mesurées séparément ; variante ZFP-compressed-array en option.
- **Tailles** : 64, 128, 256, 512 ; 10 répétitions ; idle 60 s, `sleep 10` entre configurations, une fenêtre de mesure par phase.

## 8. Architecture retenue

Conforme à celle du prompt, avec `third_party/` (SZ3 compilé localement), un `Makefile` principal (CMake en option), un unique exécutable `gcbench` paramétré (`--algo`, `--method`, `--n`, `--eb`, `--phase`, `--duration`) qui attend un déclencheur avant de mesurer, et `scripts/run_experiments.sh` qui lance PowerJoular sur son PID, reprend les runs interrompus (fichier de suivi) et n'écrase jamais les résultats bruts (répertoire horodaté par campagne).

## 9. Actions nécessitant l'accord de l'utilisateur

1. `sudo apt install latexmk texlive-science texlive-bibtex-extra biber valgrind` (rapport + vérif. mémoire) — ≈ quelques centaines de Mo.
2. Téléchargement SDRBench (CESM-ATM : ~1–2 Go) dans `data/raw/` (20 Go libres).
3. Clonage + compilation locale de SZ3 dans `third_party/` (sans sudo).
4. Exécution de PowerJoular avec sudo (règle sudoers limitée à `/usr/bin/powerjoular`, ou saisie manuelle du mot de passe par l'utilisateur).
5. Conditions de mesure : brancher le secteur ; optionnellement gouverneur `performance` / turbo désactivé pendant les campagnes (sudo).
6. Rangement des PDF de cours dans `docs/cours/` (déplacement de fichiers existants).

## 10. Avancement (2026-12-13, après validation)

- CESM-ATM téléchargé et extrait (voir `data/PROVENANCE.md`).
- SZ3 v3.4.0 (commit 592df79) compilé dans `third_party/install` (zstd système, Release) ; `sz3_smoke_test` OK ;
  appel C de `SZ_compress_args`/`SZ_decompress` (double, ABS 1e-4, 256×256) : erreur max 9,99e-5 ≤ borne.
- Constat : κ(blocs bruts) ≈ 1e10–1e12 → décision à prendre sur la transformation des matrices pour Gauss.
- Rapport : `report/main.tex` compile proprement (`latexmk -pdf`, biber) après installation des paquets LaTeX.
- Gauss (pivot partiel) : `tests/test_gauss.c`, 62 vérifications OK, aussi sous ASan/UBSan.
- **Décision (validée par l'utilisateur, 2026-12-13)** : mesuré sur TS, PSL, CLDHGH, FLDSC (n = 64…512, blocs centraux),
  une perturbation uniforme de 1e-4·(max−min) sur un bloc brut donne ‖x−1‖∞ = 10 à 400 (κ ≈ 1e10–1e12), contre
  1e-8 à 2e-4 pour A = B + diag(Σⱼ|bᵢⱼ|) (κ ≈ 2–50). ⇒ **campagne énergie sur A = B + diag(Σⱼ|bᵢⱼ|)** (Gauss) et sur
  sa version symétrisée (Cholesky) ; **tableau de qualité numérique complémentaire sur les blocs bruts** (sans PowerJoular).
  Script : à intégrer dans `scripts/` (prototype numpy utilisé pour ce constat).
- Cholesky : `tests/test_cholesky.c`, 57 vérifications OK.
- Phase compression (étapes 8–12) : `src/sdrbench.c` (lecteur + constructions), `src/codec.c` (zfp 1.0.1 accuracy / SZ3 ABS,
  même ε = r·(max−min)), `tests/test_codec.c` (205 vérif.), `src/gcbench.c` (une phase mesurée par processus, fenêtre fixe,
  synchronisation `--wait` / `READY <pid>`), `scripts/run_experiments.sh` (+ `config/campaign.conf`, `config/pilot.conf`),
  `scripts/run_quality.sh` → `results/csv/quality_*.csv`, `scripts/make_quality_tables.py` → `report/tables/`.
  Choix : on compresse le **bloc B** (donnée scientifique) ; la construction de A est faite après décompression (même code pour
  brut/zfp/SZ) ⇒ Ã de Cholesky exactement symétrique.
- Constat qualité : borne respectée partout ; SZ3 atteint ≈ ε, zfp ≤ 0,31 ε ; sur blocs bruts toute compression sauf zfp 1e-6 casse Gauss.
- **Reste** : pilote PowerJoular (sudo, à lancer par l'utilisateur), script d'analyse énergie (format CSV PowerJoular à confirmer
  sur le pilote), campagne complète, graphiques, chapitres contexte/méthodologie/résultats/conclusion.
- **Pilote 1 (campaign_20261213-031755, 28/28 jobs)** : la chaîne fonctionne (sudo, PID, traces), mais l'analyse
  (`scripts/analyze_energy.py`) montre une fenêtre couverte à ~80 % seulement dans 26 runs sur 28 : PowerJoular `-p` s'arrête quand le
  PID disparaît et perd l'échantillon de la dernière seconde. Correction : `gcbench --hold 2` (processus maintenu, au repos,
  après la fenêtre). Ce pilote est conservé tel quel mais **invalide pour l'énergie** ; pilote à relancer.
- Format PowerJoular 1.1.1 confirmé : `X.csv` (Date, CPU Utilization, Total Power, CPU Power, GPU Power), `X.csv-PID.csv`
  (Date, CPU Utilization, CPU Power), dates locales non complétées par des zéros, ms avec `-c`. Repos ≈ 6,5 W.
- **Pilote 2 (campaign_20261213-032924, secteur, 28/28)** : 100 % de couverture CPU et processus sur toutes les fenêtres après
  `--hold 2`. Un échantillon `NaN************` (part processus 0/0 avant la fenêtre) est désormais ignoré par l'analyse.
  Repos 6,2 W ; calcul ≈ 25–30 W (1 cœur). Cohérence : énergie compute identique brut/zfp/SZ (même code), E/it ≈ (P−P_idle)·t_it.
  ⇒ chaîne validée, campagne complète possible.
- **Campagne complète lancée le 2026-12-13 à 03:37** : `results/measurements/campaign_20261213-033753` (872 jobs, ~11 h, fin vers 15 h).
  Pendant la campagne : rédaction seulement (chapitres 1, 2, 3, 6 ; `scripts/make_plots.py` écrit, **non testé**), aucune
  compilation ni exécution, pour ne pas perturber les mesures.
- **Après la campagne** : `analyze_energy.py` → `make_plots.py` → compiler le rapport → chapitres Résultats, Discussion, Conclusion.
- **Campagne complète terminée le 2026-12-13 à 14:37** : 872/872 jobs, 0 échec, couverture 100 % partout.
  Contrôles ajoutés à `analyze_energy.py` (données brutes intactes) :
  - ligne de base de repos : `idle_end` écartée (utilisation CPU 16,8 %, machine réutilisée) → P_repos = 7,37 ± 1,10 W (`idle_start`) ;
  - activité étrangère (utilisation totale − processus) > 5 % → 39 runs `perturbed` (06:02–06:11 tâche système, 14:17–14:36 retour utilisateur) ;
    leur E_net est +68 % en moyenne ;
  - `slow` : t_iter à plus de 25 % de la médiane de la configuration → 1 run de plus (matmul_sz_n512 calcul r2, fréquence plafonnée, 11,5 W) ;
  - 40 runs exclus (`excluded`) ; `energy_summary.csv` filtré, `energy_summary_all.csv` complet.
- `make_plots.py` testé et corrigé : 6 figures dans report/figures, tableau report/tables/energy_summary.tex.
- Rapport : chapitres 8 (Résultats), 9 (Discussion et recommandations, seuil e* = E_codec/ΔB), 10 (Conclusion) rédigés ;
  ch. 6 complété (section Filtrage). Compilation propre : 29 pages, 0 avertissement.
- Résultats clés : énergie du calcul identique brut/zfp/SZ3 (rapport 0,96–1,03) ; surcoût du codec ∝ 1/n (Gauss SZ3 : +340 % à n=64,
  +19 % à n=512) ; SZ3 : 2× moins d'énergie et 5× plus compact que zfp à r=1e-4, mais zfp 5× plus précis ; produit naïf ijk
  4,4 → 9,7 nJ/flop (sortie du cache) ; e* = 34–198 nJ/octet économisé.
- **Produit optimisé** (commit 4f90684) : `matmul_ikj` et `matmul_tiled` (T = 64), campagne
  `results/measurements/campaign_20261213-151445` (120 runs, 21 exclus), `scripts/make_plots_optim.py`, section `sec:optim`
  du ch. 8 : à n = 512, ikj consomme 3,2× moins d'énergie que le produit naïf, la version par blocs 1,8× moins.
- **Objectif 5 complété** (commit 403fe98) : figure `time_quality_vs_n` (`make_plots.py`, sans nouvelle mesure), section
  `sec:temps-qualite` du ch. 8 : temps d'une utilisation et erreur sur le résultat en fonction de n (r = 1e-4).
  Gauss : temps ×4,4 (SZ3) / ×5,3 (zfp) à n = 64, ×1,36 / ×1,58 à n = 512 ; zfp 3 à 8× plus précis que SZ3. Rapport : 32 pages.
- **État** : toutes les consignes de `projet.pdf` sont couvertes. Reste à faire par l'utilisateur : push GitHub, dépôt Moodle.
