# MinimalResolution

This is a p=3 fork of [Guozhen Wang's code](https://github.com/pouiyter/MinimalResolution)
for computing the Adams-Novikov E<sub>2</sub> page for the sphere (originally
at p=2), using the algebraic Novikov spectral sequence. See
[this repository](https://github.com/ebelmont/ANSS_data) for sample data and an
explanation of how to interpret the data files output by the program. The
rest of this README is Guozhen's original instructions.

**This branch computes Ext(BP<sub>*</sub>/3<sup>40</sup>), not
Ext(BP<sub>*</sub>).** Coefficients are integers mod 3<sup>40</sup>
(`Z3.cpp`). On the `prime3` branch that is an approximation, which breaks
down once the computation reaches algebraic Novikov filtration 40 and limits
that branch to stem + ANSS filtration < 160. Here it is the intended
coefficient ring, so the computation is exact in every filtration.

The long exact sequence of
0 → BP<sub>*</sub> —3<sup>40</sup>→ BP<sub>*</sub> → BP<sub>*</sub>/3<sup>40</sup> → 0
shows what changes: almost every class of Ext(BP<sub>*</sub>) appears twice
in Ext(BP<sub>*</sub>/3<sup>40</sup>), once as its image and once as a
"top-cell" class one Ext degree lower. So the output is roughly twice the size
of Ext(BP<sub>*</sub>), with v<sub>0</sub>-towers of height up to 40, and that
is the correct answer for this target.

The second argument L to `mr_BP` caps only the ANSS filtration s, so the
output is complete for s ≤ L − 1 in every stem up to the maximum degree.

**Interpreting the output.** The raw `<deg>_BP*.txt` tables name classes by
leading terms in the algebraic Novikov and Bockstein bases, which is hard to
read directly. `scripts/convert_e5.py` turns them into a rank table
(`E5_rank.csv`) and alpha<sub>1</sub> and beta-family product tables
(`E5_*_products.csv`), with classes named `stem_s_index`. At p = 3 the ANSS
E<sub>2</sub> page equals E<sub>5</sub>, which is where the names come from.

    python3 scripts/convert_e5.py DIR [OUT_DIR] --ext-mod-3-40

`--ext-mod-3-40` restricts to the first copy, the image of Ext(BP<sub>*</sub>)
in Ext(BP<sub>*</sub>/3<sup>40</sup>), so the result can be compared with
Ext(BP<sub>*</sub>) data. `--full-ext` keeps the unprojected output. One of
the two flags is required; with neither, the script exits without writing
anything. Output CSVs go directly into OUT_DIR (default: DIR). Beta product
tables are normalised so that beta<sub>n</sub> · 1 is the class named for
beta<sub>n</sub>.

**Other comodules.** `mr_BP_comod` (built by `sh BP_comod_compile`) runs the
same computation for Ext(BP<sub>*</sub>, M) with M one of a few built-in
comodules: the sphere, S/α<sub>1</sub>, S ∨ S<sup>1</sup>, S/3, V(1) and
S/α<sub>1</sub> ∧ S/3. Comodules killed by
I<sub>n</sub> = (3, v<sub>1</sub>, …, v<sub>n−1</sub>), such as S/3 and V(1),
are computed over BP<sub>*</sub>/I<sub>n</sub> with F<sub>3</sub>
coefficients. It needs `BPtab` but not `mr_st`:

    ./BPtab 30
    ./mr_BP_comod 30 8 alpha_1         # writes 30_alpha_1_BP*.txt
    ./mr_BP_comod --list               # the available comodules

The output has the same table formats as `mr_BP`'s, with α<sub>1</sub>
products but no β products. For a chart, convert it with
`python3 scripts/convert_e5.py DIR OUT_DIR --module --prefix 30_alpha_1`
and draw `OUT_DIR` with `data/python/solver_to_seqsee.py` from the
ANSS_prime3 repository. Adding a comodule is described in
`docs/GENERAL_COMODULES.md`; `ses_check.py` checks a two-cell complex
against the sphere's E<sub>2</sub> page using the long exact sequence.

******************************************************************************************************

The algorithm is explained in the pdf file MinimalResolution.pdf

The codes can be compiled with GCC. The GNU Multiple Precision Arithmetic Library should be installed.

******************************************************************************************************

To compile, run the following batch files:

sh st_compiling

sh BPtable_complile

sh BP_compile

*******************************************************************************************************

To get the minimal resolution for BP/I, for t<=25, s<=21 (say), run

./mr_st 25 21

To get the structure maps of the BP Hopf algebroid for t<=25, run

./BPtab 25

To get the minimal resolution for BP, for t<=25, s<=20, run

./mr_BP 25 20

*******************************************************************************************************

Warning:

The first input parameter is t. (In the p=2 original it was half of t.)

The three executalbes are dependent, and should be run in the above order. 

The s for the minimal resolution for BP/I should be at least one larger than the s for that of BP.

Any mistake of the input could result in unpredictible behaviour, usually a break-down of the program such as a segmentation error.

[EB: the p=3 version may have different restrictions on the degrees, but I haven't thought about what the rule should be.]
