# A density-dependent interfacial coefficient for Wertheim fluids

This note derives the interfacial coefficient used when `interfacial.type = "wertheim"`. See the [README](../README.md#interfacial-term) for how to enable it and how it is discretised.

**Main result.** For particles with $M$ equivalent patches, bonding volume $\Delta$ and root-mean-square distance $b$ between the centres of bonded particles,

$$
\beta k(\rho) = \frac{b^2 M^2 \Delta}{12\,(1 + 4 M \Delta \rho)}.
$$

This is a constant when few bonds are formed, and $b^2 M / (48 \rho)$ when almost all of them are.

## 1. What fixes k

We write the free energy as

$$
F[\rho] = \int \left[ f(\rho) + k(\rho)\, |\nabla \rho|^2 \right] d\mathbf{r}.
$$

Many papers use $K = 2k$ instead. Expanding $F$ to second order around a homogeneous state gives the structure factor at small wave vector $q$:

$$
\frac{1}{\rho S(q)} = \beta f''(\rho) + 2 \beta k(\rho)\, q^2 + O(q^4). \qquad (1)
$$

Since $1 / (\rho S) = 1/\rho - \hat c(q)$, where $c(r; \rho)$ is the direct correlation function of the homogeneous fluid, this is equivalent to [1, 2]

$$
\beta k(\rho) = \frac{1}{12} \int r^2 c(r; \rho)\, d\mathbf{r}. \qquad (2)
$$

Hence $k$ is a property of the homogeneous fluid and in general depends on $\rho$. Thermodynamics does not prescribe its functional form: with a gradient term of this form, stability only requires $k \geq 0$. In particular, a $1/\rho$ dependence does not follow from the ideal-gas term $\rho \ln \rho$: for an ideal gas of point particles $c = 0$, and therefore $k = 0$.

## 2. Where 1/ρ comes from: ideal connected objects

Consider an ideal gas of objects made of $n$ connected monomers, with $\rho$ the density of monomers. Only monomers of the same object are correlated, so $S(q) = n P(q)$, where $P(q) \simeq 1 - q^2 R_g^2 / 3$ is the form factor. Equation (1) then gives

$$
\beta k = \frac{R_g^2}{6 n \rho}.
$$

For Gaussian chains with bond length $b$, $R_g^2 = n b^2 / 6$ and $n$ cancels out:

- if $q R_g \ll 1$ (gradients that are weak on the scale of a chain), $\beta k = b^2 / (36 \rho)$;
- if $q R_g \gg 1$, the Debye function gives $1 / (\rho S) \simeq q^2 b^2 / (12 \rho)$, and $\beta k = b^2 / (24 \rho)$.

The $1/\rho$ is thus the entropic cost of deforming connected objects. It can also be written as $k_0 |\nabla \rho|^2 / \rho = 4 k_0 |\nabla \sqrt{\rho}|^2$, the form that appears in the theory of polymer globules [3]. The same mechanism makes the coefficient of polymer blends depend on composition [4].

## 3. Associating particles

Bonded patchy particles are also connected objects, but their connectivity depends on $\rho$ through the bonding equilibrium. In Wertheim's first-order theory [5] the probability $X$ that a patch is not bonded, and the bond probability $p = 1 - X$, are given by

$$
M \Delta \rho X^2 + X - 1 = 0, \qquad X = \frac{2}{1 + \sqrt{1 + 4 M \Delta \rho}}.
$$

### Structure factor

The theory neglects closed loops of bonds, so bonded clusters are trees. A particle has on average $M p$ bonded neighbours, and each of them leads to $(M - 1) p$ further ones, so that there are $M (M-1)^{j-1} p^j$ particles at $j$ bonds of distance. If the directions of consecutive bonds are uncorrelated, each bond contributes a factor $w(q) \simeq 1 - q^2 b^2 / 6$. Summing over $j$,

$$
S(q) = 1 + \sum_{j \geq 1} M (M-1)^{j-1} [p\, w(q)]^j = \frac{1 + p\, w(q)}{1 - (M-1)\, p\, w(q)}. \qquad (3)
$$

The sum converges only for $p < 1/(M-1)$, *i.e.* below the percolation threshold. Beyond it we use the closed form as an analytic continuation, which is justified by the next check.

### Consistency with the bulk free energy

At $q = 0$, equation (3) gives

$$
\frac{1}{\rho S(0)} = \frac{1 - (M-1) p}{\rho\, (1 + p)},
$$

which is exactly the second derivative of the ideal and bonding parts of the Wertheim free energy, whose chemical potential is $\ln \rho + M \ln X$, for any $p$. The gradient term is therefore derived from the same approximation as the bulk term.

### The coefficient

The $q^2$ term of $1/(\rho S)$ gives

$$
\beta k(\rho) = \frac{b^2}{12}\, \frac{M p}{(1 + p)^2 \rho}.
$$

Using $p / \rho = M \Delta X^2$ and $X / (2 - X) = 1 / \sqrt{1 + 4 M \Delta \rho}$, this becomes

$$
\boxed{\;\beta k(\rho) = \frac{b^2 M^2 \Delta}{12} \left( \frac{X}{2 - X} \right)^2 = \frac{b^2 M^2 \Delta}{12\,(1 + 4 M \Delta \rho)}\;} \qquad (4)
$$

Its limits are:

| Regime | Value of βk | Interpretation |
| --- | --- | --- |
| $4 M \Delta \rho \ll 1$ | $b^2 M^2 \Delta / 12$ | Equation (2) for isolated bonded pairs, whose total bonding volume is $M^2 \Delta$ |
| $4 M \Delta \rho \gg 1$ | $b^2 M / (48 \rho)$ | Fully bonded network; for $M = 2$ it is the $b^2 / (24 \rho)$ of long chains |

The $1/\rho$ law thus holds where most bonds are formed, and is cut off at $\rho \sim 1 / (4 M \Delta)$, where they break.

## 4. Consequences

**Chemical potential.** Since $k$ depends on $\rho$, the functional derivative contains an additional term:

$$
\mu = f'(\rho) - 2 \nabla \cdot (k \nabla \rho) + k'(\rho) |\nabla \rho|^2 = f'(\rho) - 2 k \nabla^2 \rho - k'(\rho) |\nabla \rho|^2.
$$

**Width of the interface on the gas side.** Far from the interface the density decays to that of the gas, $\rho_g$, over a length $\xi = \sqrt{2 k(\rho_g) / f''(\rho_g)}$. In a dilute gas $\beta f'' \simeq 1 / \rho_g$, so:

- for constant $k$, $\xi \simeq \sqrt{2 \beta k \rho_g}$, which vanishes as the gas becomes more dilute. This is the origin of the very steep profiles found at low temperature;
- for $k = k_0 / \rho$, $\xi \simeq \sqrt{2 \beta k_0}$, independent of $\rho_g$;
- for equation (4), $\xi \simeq b \sqrt{M p_g / 6}$ if the bond probability in the gas, $p_g$, is small. The interface is smoother than with a constant $k$ matched in the liquid, but it still sharpens as the gas becomes monomeric.

**Time step.** In the gas $k$ can be orders of magnitude larger than in the liquid. With a constant mobility this makes explicit integration *more* demanding. With a mobility $D \rho$ the product $k \rho$ stays bounded, and so does the stiffness of the interfacial term.

## 5. Assumptions and limitations

- **Bonding only.** Excluded volume adds a contribution to equation (2) that is usually negative. For hard spheres of diameter $\sigma$ at low density it is $-\pi \sigma^5 / 15$. This is not always negligible: hard spheres with $B_2 = 2190$ nm³ have $\sigma \simeq 10$ nm, which gives about $-2 \times 10^4$ nm⁵, against $5 \times 10^4$ nm⁵ from equation (4) in the liquid of `examples/wertheim/simple.toml` with $b = 15$ nm. Soft, open particles such as DNA nanostars need not follow the hard-sphere estimate.
- **No loops**, as in the bulk theory.
- **Uncorrelated bond directions.** Correlations between the bonds of a particle change the distances beyond the first neighbours, and hence the numerical prefactor.
- **Slowly varying density.** The gradient expansion requires $\xi \gg b$. Features of the profile sharper than $b$ are not physically meaningful, even if they are well resolved numerically.
- **One component with equivalent patches.** Mixtures require a matrix $k_{ij}(\{\rho\})$, including cross-gradient terms.

## 6. Choosing and testing b

$b$ is the only new parameter. It can be measured in simulations as the root-mean-square distance between the centres of bonded particles.

Equation (4) can be tested directly by computing $S(q)$ in homogeneous states at a few densities outside the spinodal region. According to equation (1), the slope of $1 / (\rho S)$ as a function of $q^2$, at small $q$, is $2 \beta k(\rho)$. This slope also includes the contributions neglected here, so it can be used to correct $k$, if needed.

## References

1. A. J. M. Yang, P. D. Fleming and J. H. Gibbs, *Molecular theory of surface tension*, J. Chem. Phys. **64**, 3732 (1976). [doi:10.1063/1.432687](https://doi.org/10.1063/1.432687)
2. R. Evans, *The nature of the liquid-vapour interface and other topics in the statistical mechanics of non-uniform, classical fluids*, Adv. Phys. **28**, 143 (1979). [doi:10.1080/00018737900101365](https://doi.org/10.1080/00018737900101365)
3. I. M. Lifshitz, A. Yu. Grosberg and A. R. Khokhlov, *Some problems of the statistical physics of polymer chains with volume interaction*, Rev. Mod. Phys. **50**, 683 (1978). [doi:10.1103/RevModPhys.50.683](https://doi.org/10.1103/RevModPhys.50.683)
4. P.-G. de Gennes, *Dynamics of fluctuations and spinodal decomposition in polymer blends*, J. Chem. Phys. **72**, 4756 (1980). [doi:10.1063/1.439809](https://doi.org/10.1063/1.439809)
5. M. S. Wertheim, *Fluids with highly directional attractive forces. I. Statistical thermodynamics*, J. Stat. Phys. **35**, 19 (1984). [doi:10.1007/BF01017362](https://doi.org/10.1007/BF01017362)
