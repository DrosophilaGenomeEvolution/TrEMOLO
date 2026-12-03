# Audit des regroupements, fréquences et délétions — 13 novembre 2026

Cet audit vérifie le checkout `770cf4f` par inspection du code et par cas
contrôlés exécutés dans `TrEMOLO-3.simg`, dont deux vrais BAM indexés. Il examine
également les sorties **existantes** de `../work_v3_test` : leur métadonnée
indique le commit `39f91cac490edf07251a18727f6e10ee4709b832` avec modifications.
Ces observations ne constituent pas une nouvelle exécution complète du checkout
actuel ni un benchmark de justesse biologique.

Les constats ci-dessous décrivent le code audité le 13 novembre. Le commit
[`a40dc73`](https://github.com/DrosophilaGenomeEvolution/TrEMOLO/commit/a40dc73)
a ensuite séparé les preuves INS et DEL et corrigé leur traitement dans le rapport.

Les [résultats détaillés](validation/2026-11-13-methodology.json) conservent
les exemples, les empreintes du code inspecté et celle de la table examinée.
Les scripts et BAM de reproduction locaux sont dans
`/tmp/tremolo-methodology-20261113/` (`reproduce.py`, `extra.py`, puis
`deletion-extraction.py`, exécutés
avec `singularity exec ../TrEMOLO-3.simg python3 …` depuis le dépôt).
Les algorithmes scientifiques ne sont pas modifiés par cet audit.

## 1. Mesurer la dispersion avant de perdre les positions originales

Oui, une mesure est nécessaire. Deux positions distantes de 90 bp retenues dans
un groupe de 100 bp doivent garder cet écart visible. Sans vérité connue,
**dispersion des preuves** et **déplacement par rapport au représentant** sont
des termes plus précis qu'erreur de localisation. Une représentation décalée
peut être biologiquement équivalente dans une région répétée ; deux insertions
proches peuvent également être distinctes.

Le code utilise plusieurs regroupements différents :

- `cluster_alignment_candidates.py` reprend les coordonnées du premier candidat
  comme en-tête commun aux séquences d'un groupe CIGAR. Les positions originales
  existent encore dans le BED des candidats, mais les en-têtes seuls ne permettent
  plus de mesurer la dispersion.
- `merge_outsider_te_evidence` dans `workflow/rules/outsider_te.smk` utilise
  `bedtools cluster`, puis retient certains représentants, et élimine d'autres
  appels par proximité entre canaux. Les liens membre → représentant ne sont
  pas exportés comme un audit complet de fusion.
- Les groupes `proximity_groups` du rapport ont déjà un champ `span` visible,
  mais sont calculés **après** ces traitements sur les appels finaux. Ils ne
  révèlent pas les candidats supprimés en amont.

Un cas exécuté avec la règle actuelle place trois insertions de la même famille
aux positions 100, 190 et 280 dans un seul groupe avec `-d 100`, puis conserve
celle de position 100. La portée est donc 180 bp. `bedtools cluster` permet le
chaînage ; sa distance n'est pas une borne de diamètre du groupe.

Dans la sortie existante, les 176 groupes CIGAR bruts comprennent 18 groupes
dont la portée dépasse 50 bp. Après sélection du premier alignement par nom de
read, comme dans le formateur actuel, il en reste 15 au-delà de 50 bp. Le groupe
le plus étendu couvre 611 bp pour 55 reads distincts. Ce sont des **candidats
avant classification TE**, pas 176 loci TE validés.

Pour chaque groupe et chaque étape de fusion, conserver :

| Mesure | Sens |
| --- | --- |
| Identifiants des membres et du représentant | Traçabilité des suppressions et associations |
| Coordonnées originales et système de coordonnées | Mesure avant remplacement par la position commune |
| Nombre d'alignements et de reads distincts | Évite de confondre alignements supplémentaires et molécules indépendantes |
| Minimum, maximum et `span_bp` | Portée complète des points de cassure |
| Médiane et écart absolu médian (MAD) | Dispersion robuste, avec une politique explicite de sélection par read |
| Décalage signé de chaque membre et maximum absolu | Déplacement par rapport à la position finalement publiée |
| Type, famille, orientation, canal, longueur et séquence | Vérification de la compatibilité des événements |

Pour les délétions, mesurer séparément les deux extrémités et les longueurs ;
un simple écart entre points de départ est insuffisant. Afficher dans le rapport
la portée, le déplacement maximal et un petit graphique des positions/membres.
Les groupes à plusieurs amas de positions doivent être signalés pour examen.
Les alertes doivent être calibrées ; un seuil arbitraire ne prouve pas une erreur.

## 2. Ce que signifie « E masque I »

Dans `count_outsider_frequency.py`, une preuve `E` signifie qu'un **alignement**
ne montre pas de preuve reconnue du variant dans la fenêtre. Elle n'établit pas
à elle seule que le read traverse correctement les deux flancs d'un site vide.
Le même read peut avoir un alignement principal avec insertion et un alignement
secondaire sans cette insertion. Les candidats et leurs preuves sont ensuite
agrégés par événement/read.

Le BAM contrôlé contient trois reads distincts :

| Read | Alignements retenus par le compteur |
| --- | --- |
| r1 | Principal avec insertion (`I`), secondaire sans insertion (`E`) |
| r2 | Insertion (`I`) |
| r3 | Pas d'insertion reconnue (`E`) |

Le tri place `E` avant `I` pour r1. L'agrégateur marque r1 comme déjà traité et
ignore son `I`. Le fichier brut produit **1/3 = 33,33 %**, alors que les deux
alignements principaux porteurs de l'insertion représentent 2/3 des reads de
ce cas construit. La correction PRECISE et le plancher de support du caller
peuvent compenser certains cas : il ne faut pas en déduire que toutes les
fréquences finales ont cette erreur ou ce facteur.

Dans la sortie existante, 13 groupes événement/read ont E+I, 12 E+H, 3 E+S et
19 E+D. Les groupes E+D ne subissent pas la même priorité de tri : **D précède E**.
Ce sont des conflits de preuves à examiner, pas un décompte d'erreurs finales.

La correction doit évaluer les alignements et les deux flancs, dédupliquer les
molécules et conserver un état ambigu lorsque nécessaire. Donner automatiquement
priorité à n'importe quelle insertion serait insuffisant.

## 3. Délétions INSIDER : fréquence absente et problème de géométrie

`prepare_insider_frequency_intervals` prend uniquement
`INSIDER_INSERTION_CSV`. Les délétions/contractions sont détectées et publiées,
mais **leur fréquence n'est pas calculée**. `build_te_infos.py` recherche une
ligne de fréquence qui n'existe pas et publie `NONE`.

Dans la sortie examinée, les 176 appels concernés (163 DELETION et 13
Repeat_contraction) ont tous `FREQ=NONE`. Cela signifie fréquence indisponible,
jamais fréquence nulle.

Le sens des opérations dépend de l'assemblage sur lequel les reads sont mappés :

| Événement | État de `DATA.GENOME` | Preuve de l'allèle alternatif dans les reads |
| --- | --- | --- |
| INSIDER insertion relativement à REFERENCE | Contient le TE | Une délétion CIGAR peut soutenir le site sans TE |
| INSIDER délétion relativement à REFERENCE | TE manquant, totalement ou partiellement | Une insertion CIGAR peut soutenir les bases présentes dans REFERENCE |
| OUTSIDER délétion relativement à GENOME | Contient la séquence supprimée dans certains reads | Une délétion CIGAR soutient l'absence de cette séquence |

Il faut distinguer absence totale, fragment résiduel et contraction. Le label
« délétion » décrit la comparaison des séquences ; il ne démontre pas une
excision ou l'histoire évolutive du locus.

Le calcul existant de site vide pour les **insertions** INSIDER a aussi un défaut
reproduit avec un BAM réel : pour un candidat `[200,300)`, une délétion CIGAR
`[100,200)` de même taille est comptée car sa fin touche le début du candidat.
Elle ne supprime pourtant pas le candidat. Le code vérifie une seule extrémité
avec un `or` ; les deux frontières doivent être contrôlées dans leur ordre.
Il omet aussi N et X dans le déplacement sur la référence.

Enfin, la formule `(profondeur moyenne des flancs − sites vides) / profondeur`
peut produire un support négatif : un cas contrôlé avec profondeur 2 et 3 reads
comptés vides donne −50 %. Un zéro de profondeur devient historiquement 0 %.
Ces limites concernent l'estimation existante des insertions INSIDER et ne
constituent pas un estimateur des délétions INSIDER.

Pour les DEL INSIDER, évaluer un comptage des reads sur les allèles locaux
présent/absent, ou un mapping supplémentaire sur la référence contenant le TE,
avec coordonnées et preuves explicites aux deux extrémités. Dans un cas
biallélique, rapporter `n_present`, `n_absent`, `n_ambiguous`, le nombre de reads
informatifs et `100 × n_present / (n_present + n_absent)`. La fréquence de la
délétion est son complément sur le même dénominateur. Les loci multi-alléliques
nécessitent une attribution plus détaillée des preuves.

## 4. Autres défauts confirmés dans le traitement des délétions

1. **Mélange des types lors de la fusion OUTSIDER.** Avec une INS de famille
   roo à 100 et une DEL roo à 190, l'algorithme de regroupement actuel conserve
   l'INS et supprime la DEL. Les comparaisons examinent la famille et le groupe,
   sans partition explicite par type. Elles ne contrôlent pas non plus
   systématiquement l'orientation ou la similarité de séquence.
2. **Filtre DEL différent entre backends.** L'option d'exclusion a la valeur
   `<DEL>` par défaut. L'adaptateur Sniffles 2 normalise cette valeur en DEL et
   exclut la délétion. La branche historique VCF 4.1 compare DEL à `<DEL>` et la
   conserve. Deux VCF synthétiques avec la même délétion et une séquence explicite
   reproduisent cette différence. Une comparaison des backends doit harmoniser
   ce contrat avant d'interpréter les écarts de nombres d'appels. Lorsque les
   DEL sont explicitement conservées dans les deux adapters, le cas VCF ancré
   de 10 bp produit une séquence de 11 bp en Sniffles 1 (base d'ancrage incluse)
   et de 10 bp en Sniffles 2 (ancrage retiré). La normalisation de séquence doit
   donc être harmonisée aussi.
3. **Taille des délétions INSIDER remplacée par celle du site vide.** Les TSD
   sont recherchées sur les flancs du site dans GENOME, puis leur taille calculée
   remplace `SIZE_TE`. Exemple existant `297|Assemblytics_w_973` : alignement TE
   de 6 995 bp, `SV_SIZE=7000`, mais `SIZE_TE=0`. Sept appels de délétion ont une
   taille TE finale nulle dans la sortie examinée. Il faut séparer taille du TE
   supprimé, intervalle résiduel dans GENOME et résultat d'analyse des flancs.
   Un motif partagé aux flancs d'un site vide n'est pas à lui seul une TSD validée
   autour d'une copie de TE présente.
4. **Classe de rapport pour INS_DEL.** Ce suffixe marque une insertion proche
   d'une délétion INSIDER. `normalize_event_type` classe pourtant INS_DEL comme
   délétion car il cherche DEL avant INS. Le tableau des détecteurs emploie une
   autre règle et le compte comme insertion. La classe biologique et le contexte
   de chevauchement doivent être représentés séparément.

5. **Extraction de reads commune aux INS et DEL OUTSIDER.**
   `parse_bam_found_ins.py` reçoit aussi les événements DEL, mais recherche
   systématiquement des opérations CIGAR I sans vérifier le type de l'événement.
   Un cas BAM contrôlé sans aucune opération D, avec deux reads contenant une I
   voisine, émet deux séquences de reads étiquetées DEL en plus de la séquence
   VCF. Le fragment supprimé doit venir de l'assemblage qui le contient ; les
   reads portant une délétion fournissent ses jonctions, pas les bases supprimées.
   La classification TE et les preuves de jonction doivent être distinguées.

La formule OUTSIDER DEL actuellement documentée mesure la **présence du TE** :
`100 × (total − support_DEL) / total`. Ce complément n'est pas à lui seul un bug,
mais son sens doit être explicite. Le compteur brut reconnaît des délétions sur
la base d'une taille minimale et d'une extrémité proche : des suppressions plus
larges ou de limites différentes peuvent entrer dans le compte. Cette preuve
mérite les mêmes vérifications des deux frontières que les sites vides INSIDER.

## Priorité proposée

Avant de modifier les seuils ou de passer Sniffles 2 par défaut :

1. Corriger les erreurs déterministes de contrat : type INS/DEL dans les fusions,
   filtre identique entre callers, tailles des délétions et classe INS_DEL.
2. Ajouter la traçabilité des groupes et les mesures de dispersion **avant** la
   suppression des candidats, puis les exposer dans le rapport.
3. Introduire un estimateur de présence/absence avec états de qualité et preuve
   sur les deux frontières ; prendre en charge les DEL INSIDER avec leur géométrie.
4. Valider séparément les changements de comptage et de regroupement sur des
   allèles connus, des insertions proches et des mélanges de fréquences connues.

Les tests d'exécution et de compatibilité du 10 novembre ont vérifié le
fonctionnement du pipeline et ses sorties attendues. Les reproductions de cet
audit révèlent des limites scientifiques supplémentaires ; elles empêchent
notamment de présenter la fréquence des délétions INSIDER comme une fonctionnalité
validée et complète.

## Sources méthodologiques

- [BEDTools cluster](https://bedtools.readthedocs.io/en/latest/content/tools/cluster.html) :
  distance de regroupement et conservation des identifiants de groupe.
- [Truvari: refined structural variant comparison preserves allelic diversity](https://pmc.ncbi.nlm.nih.gov/articles/PMC9793516/) :
  comparaison des variants utilisant position, type, taille et similarité de
  séquence ; la proximité seule ne suffit pas à établir l'identité des allèles.
