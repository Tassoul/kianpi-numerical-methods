# kianpi-numerical-methods
P1 finite element solver for 2D reaction-diffusion problems in MATLAB

# FEM P1 — Helmholtz Modifiée (MATLAB)

> Résolution par éléments finis P1 de l'équation de réaction-diffusion sur un domaine carré 2D, avec conditions aux limites de Neumann homogènes.

---

## Équation résolue

```
u - Δu = f      sur Ω = [0,L] × [0,H]
∇u · n = 0      sur ∂Ω   (Neumann homogène)
```

La formulation faible discrétisée conduit au système linéaire :

```
(M + K) · U = F
```

| Matrice | Rôle |
|---------|------|
| **M** | Matrice de masse — terme de réaction |
| **K** | Matrice de rigidité — terme de diffusion |
| **F** | Vecteur second membre — terme source |

---

## Fonctionnalités

- Maillage triangulaire de Delaunay avec perturbation des nœuds intérieurs (évite les triangles dégénérés)
- Éléments finis P1 (fonctions de forme linéaires par morceaux)
- Matrice de masse **consistante** (non diagonalisée / non "lumpée")
- Assemblage en matrices **sparse** (économie mémoire)
- Résolution directe par factorisation LU creuse (UMFPACK via opérateur `\`)
- **Deux modes de simulation** (voir ci-dessous)
- Validation numérique automatique (mode uniforme)
- Visualisation 3 panneaux avec fond sombre, éclairage 3D et isovaleurs

---

## Modes disponibles

### Mode `uniforme`

La source est constante sur tout le domaine : `f = 1`

La solution exacte est `u = 1` partout (vérifiable analytiquement).
Ce mode sert à **valider l'implémentation** — l'erreur numérique attendue est de l'ordre de `1e-12`.

### Mode `source_locale`

La source est concentrée dans un disque circulaire centré au milieu de la plaque :

```
       | 50    si dist( (x,y), centre ) < R
f(x,y) =|
       |  0    sinon
```

Ce mode simule une **chauffe par induction circulaire** sur une plaque isolée thermiquement sur ses bords.

---

## Structure du projet

```
fem-helmholtz-p1/
│
├── fem_helmholtz_p1.m     # Script MATLAB principal
└── README.md              # Ce fichier
```

---

## Utilisation

### Prérequis

- MATLAB R2019b ou supérieur
- Aucune toolbox externe requise

### Lancer la simulation

1. Ouvrir `fem_helmholtz_p1.m` dans MATLAB
2. Modifier le paramètre `MODE` (ligne ~59) :

```matlab
MODE = 'uniforme';        % Validation numérique
% ou
MODE = 'source_locale';   % Simulation chauffe par induction
```

3. Exécuter le script (`F5` ou bouton **Run**)

### Paramètres modifiables

| Paramètre | Description | Valeur par défaut |
|-----------|-------------|:-----------------:|
| `L`, `H` | Dimensions du domaine [m] | `1.0` |
| `nx`, `ny` | Nombre de nœuds par direction | `30` |
| `f_source` | Intensité source (mode uniforme) | `1.0` |
| `f_chauffe` | Intensité source (mode local) | `50.0` |
| `R_chauffe` | Rayon du disque de chauffe [m] | `0.15` |

---

## Résultats attendus

### Mode `uniforme`

```
Max(U)       :  1.0000000000
Min(U)       :  1.0000000000
Erreur L_inf :  ~1e-12   [OK — Très bonne précision]
```

### Mode `source_locale`

La solution présente un pic centré en `(0.5, 0.5)` avec une décroissance régulière vers les bords (condition de flux nul).

---

## Rappels théoriques

### Fonctions de forme P1

Sur chaque triangle de sommets `(x1,y1)`, `(x2,y2)`, `(x3,y3)`, les fonctions de forme sont **linéaires** :

```
phi_i(x,y) = (a_i + b_i*x + c_i*y) / (2 * Aire)
```

Leurs gradients sont **constants** sur chaque triangle :

```
grad(phi_i) = [ b_i,  c_i ] / (2 * Aire)
```

Avec :

```
b = [ y2-y3,  y3-y1,  y1-y2 ]
c = [ x3-x2,  x1-x3,  x2-x1 ]
```

### Matrice de rigidité élémentaire (3x3)

```
Ke(i,j) = ( b_i*b_j + c_i*c_j ) / ( 4 * Aire )
```

### Matrice de masse élémentaire consistante (3x3)

```
         Aire   | 2  1  1 |
Me  =   -----   | 1  2  1 |
          12    | 1  1  2 |
```

### Vecteur de charge élémentaire (3x1)

```
Fe(i) = f_local * Aire / 3
```

---

## Pourquoi ce problème est bien posé ?

Contrairement au Laplacien pur avec Neumann :

| Problème | Système | Singulier ? |
|----------|---------|:-----------:|
| `-Δu = f` + Neumann pur | `K · U = F` | Oui — noyau = constantes |
| `u - Δu = f` + Neumann | `(M+K) · U = F` | Non — définie positive |

Le terme de réaction `u` assure la **coercivité** de la forme bilinéaire, ce qui garantit l'unicité de la solution sans condition de compatibilité sur `f`.

---

## Auteur

**KIANPI TASSOULA Maxime Osias**  
Master 2 — Ingénieurie Mécatronique / Calcul scientifique 
2026

---

## Licence

[MIT](https://opensource.org/licenses/MIT) — Libre d'utilisation, de modification et de redistribution avec attribution.
