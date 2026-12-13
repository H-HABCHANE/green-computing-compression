# Provenance des données

- **Jeu** : SDRBench, CESM-ATM (simulation climatique, atmosphère, modèle CESM). Fournisseur : Mark Taylor (SNL).
- **Page officielle** : https://sdrbench.github.io/datasets.html
- **Archive** : https://g-d0cd3f.fd635.8443.data.globus.org/raw-data/CESM-ATM/SDRBENCH-CESM-ATM-1800x3600.tar.gz
  (1 479 128 264 octets, téléchargée le 2026-12-13, SHA-256 dans `raw/CESM-ATM/SHA256SUMS`)
- **Métadonnées officielles** : `raw/CESM-ATM/template_data.txt`, `raw/CESM-ATM/property-cleared.txt`
  (ce fichier décrit la variante *cleared*, pas l'archive téléchargée : les statistiques peuvent différer légèrement).
- **Format** : 79 champs 2D, 1800 × 3600, float32 binaire brut little-endian, ordre C (1800 = dimension lente, 3600 = rapide).
  Fichiers `extracted/1800x3600/<CHAMP>_1_1800_3600.f32` (25 920 000 octets chacun).
- **Vérifications (2026-12-13)** : 79 fichiers de taille correcte, aucune valeur NaN/Inf ;
  12 champs contiennent des valeurs de remplissage ≥ 1e30 (AEROD_v, ODV_*) et sont exclus.
- **Conditionnement des blocs centraux (SVD numpy, double)** : κ₂ ≈ 1e10 à 1e12 pour CLDHGH, TS, FLDSC, TAUX, PSL
  (n = 64…512) ; rang numérique (seuil 1e-7) très inférieur à n : les champs lisses donnent des blocs quasi singuliers.
