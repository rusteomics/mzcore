# Molecular formulas

A molecular formula is a very general term, it basically means a something like "a formulaic description of a molecule". This could be a full structure (like a picture, SMILES, or InCHI), a linearised semistructral formula like `CH3(CH2)5COOH`, a composition `C7H14O2`, or even a ratio `C3.5H7O1`. But this article will describe a handful of compositional molecular formulas. There are many different formats out here, because the general concept is very simple, just a list of elements and how much of each there is. In actuality though there are some more details to handle, how to write isotopes, charges, are isotope shorthands allowed (D/T), are other building blocks allowed, are substructures allowed, and many more.

## ProForma

The notation used in ProForma is fully described and allows many complex features. Parsing it is not too hard however. This notation follows the basic structure of element followed by the amount: `C1H4O1` and the number one can be left out if desired: `CH4O`. It denotes isotopes by enclosing the entire element amount pair with square brackets: `[13C1]H4O1`. Whitespace between the elements is allowed but not required. The element names are case sensitive and have to be written using standard capitalisation to prevent any ambiguities if the amount is missing: `CO` is `C1O1` and `Co` is `Co1` (Cobalt). Negative element amounts are allowed. Finally, since version 2.1 charges can be added at the end using `:z` followed by the charge with a sign: `Na:z+1`.

The specification urges the writer to sort the elements in Hill notation (see below) when writing out formulas.

Some examples:

- `C8H13N1O5Na1:z+1`
- `C8H13[15N1]O5`
- `C10H10Co`
- `C 8 H 10 N 4 O 2`

It is defined in the ProForma standard page 22 & 36. https://github.com/HUPO-PSI/ProForma/blob/master/SpecDocument/ProForma_v2.1_Final.pdf. The standard is inspired by the ChemForma proposal: https://github.com/rfellers/chemForma.

## Unimod

The Unimod notation uses predefined composition blocks followed by the amount enclosed by round brackets: `C(2)`. The list of composition blocks is listed in the documentation and contains elements, isotopes, and even some entire molecules. Only the blocks `13C`, `15N`, `18O`, and `2H` are defined for isotopes, but this shows a general rule of putting the isotope number before the element with no space between that can be easily extended to all other elements and isotopes. The blocks have to be separated from each other using spaces and if the amount is one this can be left out: `C H(2) O(1)`. Negative element amounts are allowed.

| Symbol | Full name | Composition (in ProForma notation) |
| --- | --- | --- |
| Ac  | Acetate | C2H2O1 |
| Me  | Methyl | C1H2 |
| dHex | Deoxy-hexose | C6H10O4 |
| Hep | Heptose | C7H12O6 |
| Hex | Hexose | C6H10O5 |
| HexA | Hexuronic acid | C6H8O6 |
| HexN | Hexosamine | C6H11N1O4 |
| HexNAc | N-Acetyl Hexosamine | C8H13N1O5 |
| Kdn | 3-deoxy-d-glycero-D-galacto-nonulosonic acid | C9H14O8 |
| Kdo | 2-keto-3-deoxyoctulosonic acid | C8H12O7 |
| NeuAc | N-acetyl neuraminic acid | C11H17N1O8 |
| NeuGc | N-glycoyl neuraminic acid | C11H17N1O9 |
| Pent | Pentose | C5H8O4 |
| Phos | Phosphate | H1P1O3 |
| Sulf | Sulphate | S1O3 |
| Water | Water | H2O1 |

Some examples:

- `H(25) C(8) 13C(7) N 15N(2) O(3)`
- `H(6) C(4) N(2) dHex`
- `C(1) 13C(1) H(6)`
- `Water`

The notation is described at https://www.unimod.org/fields.html, and the composition blocks are described at https://www.unimod.org/masses.html, and formulas defined at the bottom of the unimod.xml export.

## PSI-MOD

Isotopes have to be encased in round brackets and listed before elements `(15)N`. Elements and element amounts have to be separated by spaces. The elements have to be sorted according to the Hill system. Element numbers can be negative if used as a difference formula. If a modification in PSI-MOD is charged the charge is stored separately in the `FormalCharge` field.

Some examples:

- `(12)C -5 (13)C 5 H 1 N 3 O -1 S 9`
- `C 6 H 10 N 0 O 5`
- `C 3 H 5 N 1 O 1 Se 1`

A description is available here: https://github.com/HUPO-PSI/psi-mod-CV.

## XLMOD

Element symbols are directly followed by their occurrence, each element is separated by spaces. Negative occurrence is indicated by starting the element block with a minus. Isotopes are indicated by writing the isotope number before the element, behind a minus if the occurrence is negative. `D` is allowed as a shorthand indicating deuterium or `2H`.

- `C7 D10 H2 N4`
- `-C1 -2H2 O1`
- `13C6 H6 O2`
- `C28 H41 N6 O11 S1`

A description is available here: https://github.com/HUPO-PSI/xlmod-CV.

## RESID

Element symbols are followed by their amount separated by a space and separated from the next element with a space as well. A charge can be appended at the end as `+` or `-n`, there are no doubly charged examples in RESID and it is not worked on anymore but a double charge would likely be written `+2`. The most interesting aspect is that in the RESID file there sometimes are multiple formulas separated by commas `,`. This is used for ambiguous amino acids like B and Z. There does not seem to be a system for isotopes.

Some examples:

- `C 19 H 36 N 1 O 2 S 1 +`
- `C 17 Fe 7 H 18 Mo 1 N 4 O 9 S 10`
- `C 0 H -2 N 0 O 0 Se -1`
- `C -1 H 0 N 0 O -2`
- `C 4 H 5 N 1 O 3, C 4 H 6 N 2 O 2`

## Hill ordering

This is a common system for normalising molecular formulas. If the formulas contains carbon put carbon at the front followed by hydrogen `C1H4O1` all other elements follow in alphabetical order of their symbol. If there is no carbon all elements are sorted alphabetically. Single letter elements sort before two letter elements, and isotopes are undefined apparently. But I propose to order these starting with the natural (or undefined) isotope then the lowest number and ending with the highest, so `C1[12C1][13C1]`.

- https://en.wikipedia.org/wiki/Chemical_formula#Hill_system
- 10.1021/ja02046a005

## Overview

| Feature | ProForma | Unimod | PSI-MOD | XLMOD | RESID |
| --- | --- | --- | --- | --- | --- |
| Element | `H` or `H1` | `H` or `H(1)` | `H 1` | `H1` | `H 1` |
| Negative amount | `H-1` | `H(-1)` | `H -1` | `-H1` | `H -1` |
| Isotope | `[2H4]` | `2H(4)` | `(2)H 4` | `2H4` or `D4` | Impossible |
| Separation | None or space | space | space | space | space |
| Charge | `:z±n` | Impossible | Impossible | Impossible | `±n` |
| Comparison | `C2[13C1]H8ON-1` | `C(2) 13C H(8) O N(-1)` | `C 2 (13)C 1 H 8 O 1 N -1` | `C2 13C1 H8 O1 -N1` | `C 3 H 8 O 1 N -1`\* |

Special cases:
- Unimod: Other bricks are allowed `Me(1) Ac Kdo(2)`
- XLMOD: `D` is allowed as shorthand for `2H`
- RESID: Multiple formulas can be put in one definition `H 1, H 1`
- \*RESID: 13C cannot be represented so exchanged for normal C here.

TODO: maybe look into the format used by ChEBI (rdkit generalised molecular formula)