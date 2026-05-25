# Conduction Thermique par Éléments Finis (MFEM)

Simulation de la conduction thermique transitoire par la méthode des éléments finis, basée sur la bibliothèque [MFEM](https://mfem.org/). Export des résultats au format ParaView (VTU).

---

## Aperçu

Ce projet résout l'équation de la chaleur en **régime transitoire** via une formulation **espace-temps** : le maillage est 3D, où les axes $X$ et $Y$ représentent l'espace et l'axe $Z$ représente le temps. La dérivée temporelle est traitée comme un terme de convection selon $Z$, permettant de résoudre le problème transitoire en un seul système linéaire stationnaire. Le système est discrétisé par des éléments finis $H^1$ d'ordre élevé et résolu par GMRES avec préconditionnement Gauss-Seidel.

---

## Modèle physique

Ce projet résout l'équation de la chaleur en **régime transitoire** via une formulation **espace-temps** : l'axe $Z$ du maillage 3D joue le rôle de l'axe temporel. La dérivée temporelle $\partial T / \partial t$ est ainsi traitée comme un terme de convection selon $Z$.

L'équation résolue est :

$$\alpha \left( \frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} \right) + \frac{\partial T}{\partial z} = f$$

avec $z \equiv t$ et la diffusivité thermique :

$$\alpha = \frac{\lambda}{\rho \, c_p}$$

| Paramètre | Symbole | Valeur par défaut | Unité |
|-----------|---------|-------------------|-------|
| Masse volumique | $\rho$ | 1.204 | kg/m³ |
| Capacité calorifique | $c_p$ | 1006 | J/(kg·K) |
| Conductivité thermique | $\lambda$ | 26 | W/(m·K) |

> Les valeurs par défaut correspondent à l'air à température ambiante.

---

## Architecture du code

```
fem-thermal-conduction/
├── src/                     # Sources C++
├── header/                  # Fichiers d'en-tête
├── build/                   # Répertoire de compilation (CMake)
│   └── fem-thermal-conduction/
│       └── bin/             # Exécutable généré
└── SimulationResults/       # Résultats ParaView (générés après exécution)
    └── Cycle000000/
```

### Classes principales

**`SolverParameter`** — Parsing des arguments en ligne de commande via `OptionsParser`. Regroupe tous les paramètres physiques et numériques.

**`DataSaver`** — Encapsule `ParaViewDataCollection` pour l'export des champs au format VTU.

**`FEMThermalConduction`** — Orchestre la simulation :
- `SetTimeBoundaryConditions()` — impose les conditions aux limites temporelles
- `SetSpaceBoundaryConditions()` — impose les conditions aux limites spatiales (Dirichlet)
- `AssembleSystem()` — assemble la forme faible (intégrateurs de diffusion et de convection)
- `Solve()` — résout le système linéaire par GMRES
- `ExportData()` — exporte le champ de température en VTU

### Solveur linéaire

| Propriété | Valeur |
|-----------|--------|
| Méthode | GMRES |
| Préconditionneur | Gauss-Seidel (GSSmoother) |
| Tolérance absolue | $10^{-12}$ |
| Tolérance relative | $10^{-8}$ |
| Itérations max | 1500 |

---

## Compilation

### Prérequis

- [MFEM](https://mfem.org/) ≥ 4.5
- CMake ≥ 3.15
- Compilateur C++14 (`g++` ≥ 9 ou `clang++` ≥ 10)

### Build

```bash
mkdir build && cd build
cmake .. -DMFEM_DIR=/path/to/mfem
make
```

---

## Utilisation

```bash
./thermal_conduction -m ../data/star.mesh -r 2 -o 2 -d 1.204 -cp 1006 -l 26
```

| Option | Description | Défaut |
|--------|-------------|--------|
| `-m` | Fichier de maillage | `../data/star.mesh` |
| `-r` | Niveaux de raffinement uniforme | `2` |
| `-o` | Ordre des éléments finis | `2` |
| `-d` | Masse volumique (kg/m³) | `1.204` |
| `-cp` | Capacité calorifique (J/kg·K) | `1006` |
| `-l` | Conductivité thermique (W/m·K) | `26` |

Les résultats sont exportés dans le dossier `SimulationResults/`, visualisable avec [ParaView](https://www.paraview.org/).

---

## Environnement de test

| Propriété | Valeur |
|-----------|--------|
| **CPU** | AMD Athlon Silver 3050U with Radeon Graphics |
| **Architecture** | x86_64 (32-bit, 64-bit) |
| **Cœurs / Threads** | 2 cœurs, 1 thread par cœur |
| **Fréquence** | 1400 MHz – 2300 MHz (boost activé) |
| **L1d / L1i** | 64 KiB / 128 KiB |
| **L2 / L3** | 1 MiB / 4 MiB |
| **Virtualisation** | AMD-V |
| **Extensions SIMD** | SSE4.1, SSE4.2, AVX, AVX2, FMA, AES |

---

## Pistes d'amélioration

- Passage en mode parallèle avec `ParMesh` et MPI
- Support des conditions aux limites de Neumann et Robin
- Ajout d'un terme source non constant (coefficient variable)
- Activation de l'assemblage partiel (`AssemblyLevel::PARTIAL`) pour réduire l'empreinte mémoire
- Utilisation des pointeurs partagés et uniques (shared_ptr/unique_ptr)
---

## Dépendances

- [MFEM](https://mfem.org/) — bibliothèque éléments finis haute performance
- [ParaView](https://www.paraview.org/) — visualisation des résultats VTU

---

## Licence

Ce projet est distribué sous licence GNU GENERAL PUBLIC LICENSE. Voir le fichier `LICENSE` pour les détails.
