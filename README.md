# Proximité de deux brins d'ADN — Algorithme génétique

Programme en langage **C** visant à mesurer la proximité génétique entre deux brins d'ADN à l'aide d'un **algorithme génétique**. 

## Problème traité

On dispose de deux chaînes de nucléotides `C1` et `C2` de même longueur `L`, composées des bases azotées adénine (`A`), thymine (`T`), cytosine (`C`) et guanine (`G`). L'objectif est de calculer la distance minimale permettant de transformer un brin en l'autre (ou en son brin complémentaire) à partir de quatre opérations élémentaires associées chacune à un coût :

- **Changement** d'un caractère (`C_c`), de coût `W_C`
- **Effacement** d'un caractère (`E_c`), de coût `W_E`
- **Insertion** d'un caractère (`I_c`), de coût `W_I`
- **Permutation** de deux caractères adjacents (`P_c`), de coût `W_P`

Ce problème d'optimisation combinatoire étant difficile au sens de la complexité (sans algorithme polynomial connu pour garantir la solution optimale, sauf si `P = NP`), le projet repose sur une métaheuristique permettant d'obtenir de bonnes solutions en un temps raisonnable.

## Méthode utilisée : algorithme génétique

Parmi les trois approches proposées dans le sujet (recuit simulé, algorithme génétique et colonie de fourmis), ce projet implémente un **algorithme génétique**, inspiré de la théorie darwinienne de l'évolution : les meilleures solutions sont conservées et recombinées pour faire émerger des individus plus adaptés.

### Principe général

On part d'une population initiale aléatoire `P_0` composée de `N` individus (solutions admissibles du problème), puis on simule l'évolution sur `M` générations à taille de population constante `N`. À chaque génération `k`, le passage de `P_k` à `P_{k+1}` s'effectue en trois étapes :

1. **Croisement (`P_k → C_k`)** : recombinaison des gènes de deux individus selon une probabilité constante de croisement pour produire de nouveaux enfants.
2. **Sélection (`C_k → S_k`)** : évaluation de chaque individu selon la fonction objectif (coût total des opérations à minimiser) et conservation des `N` individus retenus ; les autres sont éliminés.
3. **Mutation (`S_k → P_{k+1}`)** : modification aléatoire éventuelle des individus selon une probabilité constante de mutation, afin de diversifier l'exploration de l'espace des solutions.

### Détails de l'implémentation *(à compléter selon ton code)*

- **Codage d'un individu** : `[décrire la représentation d'une solution dans projet_brin_adn_test.c]`
- **Fonction d'évaluation** : coût total pondéré des opérations (`W_C`, `W_E`, `W_I`, `W_P`) pour passer de `C1` à `C2` (ou à son complémentaire)
- **Opérateurs spécifiques** : `[préciser la méthode de sélection, le type de croisement et l'opération de mutation utilisés]`

## Structure du dépôt

```text
.
├── projet_brin_adn_test.c   # Code source C (algorithme génétique)
├── fichier_entrer.txt       # Données d'entrée (coûts et brins d'ADN)
├── fichier_parametre.txt    # Paramètres de la simulation
└── projet                   # Exécutable compilé
```

## Format du fichier d'entrée

Selon le sujet, `fichier_entrer.txt` suit la structure suivante :

```text
<W_C> <W_E> <W_I> <W_P>
<L>
<C1>
<C2>
```

- `W_C`, `W_E`, `W_I`, `W_P` : coûts respectifs du changement, de l'effacement, de l'insertion et de la permutation
- `L` : longueur commune des deux chaînes
- `C1`, `C2` : les deux brins d'ADN à comparer

## Compilation et exécution

1. Cloner le dépôt :
   ```bash
   git clone [https://github.com/adammbarki/simulation-brain-adn.git](https://github.com/adammbarki/simulation-brain-adn.git)
   cd simulation-brain-adn
   ```
2. Compiler le programme (ajouter `-lm` si nécessaire selon les bibliothèques utilisées) :
   ```bash
   gcc projet_brin_adn_test.c -o projet
   ```
3. Lancer l'exécutable :
   ```bash
   ./projet
   ```

## Crédits

- **Auteur** : Adam Mbarki ([@adammbarki](https://github.com/adammbarki)) 
