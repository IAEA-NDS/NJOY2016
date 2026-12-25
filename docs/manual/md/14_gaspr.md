# 14. GASPR

GASPR adds the gas production cross sections MT203–207 (p, d, t, ³He, α) to the PENDF tape. NJOY2016 counts the light particles given by the MT number, by the LR flags and by File 6. NJOY2016-IAEA/NDS also breaks up the particle-unstable residuals and, as an option, decays the β-delayed ones, so that the total gas production can be compared with dosimetry data such as IRDFF-II.

## 14.1 Summary of changes

- **Residuals.** Prompt breakup of ⁵He, ⁵Li, ⁸Be, ⁹B, ⁴H to ⁷H, ⁴Li, ⁶Be and ⁷B (NJOY2016: ⁸Be only); β-delayed decay of ⁸Li, ⁸B and ⁹Li (⁹Li: 50.8 % n + 2α) with `idec`=1.
- **(n,2n) without MT16.** MT875–891 are used as (n,2n) when MT16 is absent (JEFF-4.0 Be-9: helium 0.0097 → 0.986 b at 14 MeV).
- **LR=1 levels.** For MT51–91 with LR=1 the light particles of the File 6 subsections are counted; a particle given in several subsections is summed.
- **MF6/MT5.** The total p, d, t, ³He and α yields of all products are formed on the union energy grid, with the charge and nucleon balances (Section 14.3).
- **MF6/MT18.** Light charged particles given in MF6 of MT18 are counted, with a message (only FENDL-3.2 U-235 and U-238 have them).
- **Charged-particle levels with a break-up flag.** MT600–849 with LR (1, 22–36) are used instead of the sums MT103–107 (JENDL-5 C-11: proton production 12 times larger at 10.5 MeV).
- **Yields of File 6.** Each yield is evaluated with its interpolation law at the energies of MT1, also in the sums of tables; a yield table that ends with a non-zero value gives a step to zero, with a message (FENDL-3.2d Re-187 MT204 above 180 MeV). The output keeps the MT1 grid of the input tape.
- **Storage.** Allocatable yield arrays with bound checks; the MF6/MT5 yields are read with bound checks; the dictionary counts the header records of MT203–207.

## 14.2 Input

```
card 1   nendf nin nout ►idec ►mt5opt
```

| `idec` | Residuals |
|:--|:-------|
| 0 | Prompt breakup only (default; NJOY2016 broke up ⁸Be only) |
| 1 | Prompt breakup and β-delayed decays: total gas production |
| 2 | No residual decays: the particles defined by the MT number, the LR flags and the MF6 yields only |
| 3 | ACER-equivalent production: the particles that ACER puts in its production blocks, for comparison with ACE files |

| `mt5opt` | Unstable residuals given in MF6/MT5 (`idec` ≤ 1) |
|:--|:-------|
| 0 | Never decayed (default, NJOY2016) |
| 1 | Decided once per material from the charge balance (Section 14.3) |
| 2 | Always decayed |

FENDL-3.2d is processed with `idec`=1, `mt5opt`=1 (total gas production).

## 14.3 Balance of the MF6/MT5 yields

For a lumped reaction MT5 the evaluator gives the yields y~k~(E) of all products. Their charge and nucleon balances are

$$R_Z(E)=\frac{1}{Z_{\mathrm{C}}}\sum_k y_k(E)\,Z_k,\qquad R_A(E)=\frac{1}{A_{\mathrm{C}}}\sum_k y_k(E)\,A_k, \qquad (14.1)$$

where Z~C~ and A~C~ are those of the compound system (target + neutron). Both should be 1. With `mt5opt`=1, if R~Z~ ≤ 1.05 at every energy the unstable residuals of MT5 are decayed (with a warning if R~Z~ < 0.95 somewhere: incomplete product list). If R~Z~ > 1.05 anywhere, the light-particle yields are assumed to include the decay products already, the residuals are not decayed, and a warning is given. The ranges of R~Z~ and R~A~ are printed for every material. This follows the rule of NJOY2016-IAEA/NDS that a model filling in products is applied only where the evaluated yields are balanced.

## 14.4 Example

Figure 14.1 compares the helium production of B-10 with IRDFF-II for two evaluations that differ only in MF6/MT5 above 20 MeV. In JEFF-4.0 the helium yields of MT5 already contain the α particles of the decays, while the parent nuclei are still listed (R~Z~ = 1.11–1.47). `mt5opt`=1 therefore does not decay them and gives the best result (+3 %), while forced decays (`mt5opt`=2) count the α particles twice (+35–40 %). In FENDL-3.2d the yields are balanced, and both `mt5opt`=1 and 2 decay the residuals and reproduce IRDFF-II. With the NJOY2016 setting the β-delayed α particles are missing in both (−6 % and −9 %).

![Figure 14.1. B-10 total helium production (MT207) divided by IRDFF-II for three GASPR settings: JEFF-4.0 (left) and FENDL-3.2d (right). NJOY2016-IAEA/NDS vers(05Dec26); RECONR, BROADR at 293.6 K, GASPR.](fig/gaspr_b10_options.png){width=15.5cm}

```
gaspr
 -21 -23 -24 1 1 /            idec=1, mt5opt=1
```
