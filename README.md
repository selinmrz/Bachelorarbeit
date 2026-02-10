# Numerische Methoden für Randwertprobleme

Dieses Repository enthält MATLAB-Implementierungen verschiedener numerischer Verfahren zur Lösung von Randwertproblemen zweiter Ordnung. Die Methoden sind im Rahmen einer Bachelorarbeit entstanden und decken Shooting-Verfahren, Finite-Differenzen-Methoden (FDM), Finite-Elemente-Methoden (FEM) und Spektralverfahren ab.

## Inhaltsverzeichnis
- [Datenstrukturen](#datenstrukturen)
  - [Problem-Struktur (`prob`)](#problem-struktur-prob)
  - [Parameter-Struktur (`params`)](#parameter-struktur-params)
  - [Info-Struktur (`info`)](#info-struktur-info)
- [Methoden](#methoden)
  - [1. Shooting-Verfahren (Schießverfahren)](#1-shooting-verfahren-schießverfahren)
  - [2. Finite-Differenzen-Methode (FDM)](#2-finite-differenzen-methode-fdm)
  - [3. Finite-Elemente-Methode (FEM)](#3-finite-elemente-methode-fem)
  - [4. Spektralmethoden](#4-spektralmethoden)

---

## Datenstrukturen

Die meisten Funktionen in diesem Projekt verwenden ein einheitliches Schnittstellen-Design. Anstatt viele Einzelparameter zu übergeben, werden zwei Hauptstrukturen (`prob`, `params`) verwendet.

### Problem-Struktur (`prob`)
Diese Struktur definiert das physikalische/mathematische Problem.

| Feld | Typ | Beschreibung | Benötigt von |
| :--- | :--- | :--- | :--- |
| `t_span` | `[double, double]` | Das Zeitintervall $[a, b]$ (Start und Ende). | Alle |
| `bv` | `[double, double]` | Die Randwerte $[y(a), y(b)]$ (Dirichlet). | Alle |
| `f` | `function_handle` | Die rechte Seite der DGL $y'' = f(t, y, y')$. <br>Signatur: `@(t, y, yp)` | Shooting, Newton, FEM |
| `dy` | `function_handle` | Partielle Ableitung $\partial f / \partial y$. <br>Signatur: `@(t, y, yp)` | `*_newton` (Shooting) |
| `dyp` | `function_handle` | Partielle Ableitung $\partial f / \partial y'$. <br>Signatur: `@(t, y, yp)` | `*_newton` (Shooting) |
| `p`, `q`, `r` | `function_handle` | Koeffizientenfunktionen für lineare Probleme (Sturm-Liouville oder Var. Coeff). <br> Typisch: $-(py')' + qy = f$ oder ähnlich. | FDM, FEM |
| `f_fdm` / `f_sc` | `function_handle` | Rechte Seite $f(x)$ nur abhängig von $x$ (für lineare Verfahren). | FDM, Spectral |

### Parameter-Struktur (`params`)
Diese Struktur steuert die numerischen Verfahren (Gitterauflösung, Toleranzen, etc.).

| Feld | Typ | Beschreibung | Benötigt von |
| :--- | :--- | :--- | :--- |
| `N` | `int` | Anzahl der Gitterpunkte, Elemente oder Shooting-Intervalle. | Alle |
| `tol` | `double` | Toleranz für Abbruchkriterium (z.B. `1e-6`). | Shooting (iterativ) |
| `maxIt` | `int` | Maximale Anzahl an Iterationen. | Shooting (iterativ) |
| `s0` | `double` | Startschätzung für die Steigung $y'(a)$ (Initial Guess). | Single/Multiple Shooting |
| `s1` | `double` | Zweite Startschätzung (nur für Sekanten/Bisektion). | `single_shooting_bisection` |
| `solver` | `char` | Wahl des ODE-Solvers (z.B. `'ode45'`, `'ode15s'`). | Shooting |
| `opts` | `odeset` | Optionen für den MATLAB ODE-Solver (via `odeset`). | Shooting |
| `fem` | `int` | Polynomgrad der Formfunktionen (`1` = linear, `2` = quadratisch). | FEM |
| `exact_integration`| `bool` | `true` für `integral` (langsam, exakt), `false` für Gauß-Quadratur. | FEM |

### Info-Struktur (`info`)
Rückgabewert mit Metadaten zur Berechnung.

| Feld | Beschreibung |
| :--- | :--- |
| `time` | Benötigte Rechenzeit in Sekunden (`tic`/`toc`). |
| `iter` | Anzahl der benötigten Iterationen bis zur Konvergenz. |
| `s` | Ermittelte initiale Steigung(en) (nur bei Shooting). |
| `N_nodes` | Anzahl der globalen Freiheitsgrade (nur bei FEM). |

---

## Methoden

Alle Funktionen folgen (soweit nicht anders angegeben) dem Schema:
```matlab
[x, y, info] = methoden_name(prob, params);
```

### 1. Shooting-Verfahren (Schießverfahren)

Diese Methoden wandeln das RWP in ein Anfangswertproblem (AWP) um und suchen iterativ die passende Anfangssteigung.

#### Single Shooting
Löst das Problem über das gesamte Intervall in einem Stück.

*   **`single_shooting`**: Nutzt MATLABs `fzero`, um die Nullstelle der Residuum-Funktion zu finden.
*   **`single_shooting_newton`**: Implementiert das Newton-Verfahren manuell. Erfordert die analytischen Ableitungen `prob.dy` und `prob.dyp`.
*   **`single_shooting_newton_fd`**: Wie oben, berechnet die Jacobian-Matrix jedoch mittels Finite-Differenzen-Approximation (keine analytischen Ableitungen nötig).
*   **`single_shooting_bisection`**: Ein robustes, aber langsameres Bisektionsverfahren. Erfordert `params.s0` und `params.s1` (Intervall, in dem die Lösung liegt).
*   **`single_shooting_linear`**: Löst lineare RWPs durch Superposition von zwei AWPs (keine Iteration nötig).

#### Multiple Shooting
Unterteilt das Intervall in `params.N` Segmente, um Instabilitäten zu reduzieren.

*   **`multiple_shooting_newton`**: Löst das nichtlineare Gleichungssystem aller Segmente mit dem Newton-Verfahren. Benötigt analytische Ableitungen (`dy`, `dyp`). Konstruiert eine Sparse-Matrix für das Jacobin.
*   **`multiple_shooting_newton_fd`**: Newton-Verfahren für Multiple Shooting mit numerischer Approximation der Ableitungen (Finite Differenzen).

---

### 2. Finite-Differenzen-Methode (FDM)

Diskretisiert die Differentialgleichung direkt auf einem Gitter.

*   **`fdm_sl`**: Spezialisiert auf Sturm-Liouville-Probleme. Verwendet ein "Staggered Grid" (versetztes Gitter) für die Ableitungen von $p(x)$.
    *   *Benötigt:* `prob.p`, `prob.q`, `prob.r`, `prob.f_fdm`.
*   **`fdm_vc`**: Für Probleme mit variablen Koeffizienten. Assemblert die Matrix $A$ basierend auf zentralen Differenzen.
    *   *Benötigt:* `prob.p`, `prob.r`, `prob.f_fdm`.

---

### 3. Finite-Elemente-Methode (FEM)

Löst die schwache Form der DGL auf einem Gitter.

*   **`fem`**: Allgemeine 1D-FEM Implementierung.
    *   *Features:* Unterstützt lineare (`params.fem = 1`) und quadratische (`params.fem = 2`) Basisfunktionen.
    *   *Integration:* Wählbar zwischen exakter MATLAB-Integration oder schneller Gauß-Quadratur (`integral_fast.m`).
    *   *Gleichung:* Behandelt Terme für Diffusion ($p$), Konvektion ($q$) und Reaktion ($\gamma$).

---

### 4. Spektralmethoden

Verwendet globale Basisfunktionen (Chebyshev-Polynome) zur Approximation.

*   **`spectral_collocation`**: Löst das RWP durch Inversion einer vollbesetzten Differentiationsmatrix (Chebyshev-Differentiation-Matrix) im physikalischen Raum.
*   **`spectral_collocation_fft`**: Löst das Problem im Frequenzraum (Koeffizientenraum).
    *   Nutzt FFT (Fast Fourier Transform) und IFFT für die Hin- und Rücktransformation ($O(N \log N)$).
    *   Integriert die Koeffizienten zweifach, um die Lösung zu erhalten.
