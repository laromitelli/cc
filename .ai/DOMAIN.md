# Domain

The science that decides whether a change or a result is right. An
assistant that reads only the code will produce output that runs and means
nothing.

> **Status: drafted by an assistant, not reviewed by a specialist.** The
> mechanistic claims below carry real scientific weight. Treat every one as
> TO CONFIRM against primary literature before building on it.

## The problem

Cholesterol gallstones form when bile becomes supersaturated with
cholesterol, nucleation is promoted, and gallbladder motility falls. This
project targets the first two.

## The targets, and the direction each must be pushed

Direction matters more than affinity. A potent binder pushing the wrong way
is a negative result, and the code records intent in `config/targets.yaml`
as `direction:` for exactly this reason.

| Target | Gene / UniProt | Direction wanted | Reasoning |
|---|---|---|---|
| FXR | `NR1H4` / Q96RI1 | **agonist** | Bile-acid sensor, and the **best-supported** axis of the three. `Fxr−/−` mice are more gallstone-susceptible on a lithogenic diet, and the agonist GW4064 reduced stone formation in susceptible C57L mice, by restoring cholesterol solubility through increased biliary bile salt and phosphatidylcholine secretion ([Moschetta, Bookout & Mangelsdorf, *Nat Med* 2004](https://www.nature.com/articles/nm1138)). Validated chemotypes exist (obeticholic acid, tropifexor). |
| LXRα | `NR1H3` / Q13133 | **antagonist / inverse agonist (hepatic)** | See the warning below. |
| LXRβ | `NR1H2` / P55055 | **antagonist / inverse agonist (hepatic)** | As above. |
| MUC5AC | `MUC5AC` / P98088 | **assembly inhibition** | Gel-forming mucin; drives mucus nucleation and biliary sludge viscosity. |
| RXRα | `RXRA` / P19793 | **none — partner** | Obligate heterodimer partner of FXR and both LXRs. Not a target; present because it sets H12 position. |

### ⚠ The LXR direction is counter-intuitive — do not "fix" it

*Resolved 2026-12-09 against the literature. Sources at the end of this
section.*

LXR **agonism** upregulates ABCG5/ABCG8 and **increases biliary cholesterol
secretion**, which is **pro-lithogenic**. For this project an LXR agonist
hit is therefore a *negative* result. An assistant that assumes
"agonist = good", as is usual for nuclear receptors, will silently invert
the project's conclusion. `direction: antagonist` is deliberate.

**The two claims have very different support, and the manifest records
which is which via `evidence:`.**

| Claim | Support |
|---|---|
| An LXR **agonist is harmful** here | **Strong.** T0901317 and other agonists raise biliary cholesterol and gallstone prevalence in mice; the effect is abolished in `Abcg5/g8`-null animals. LXR activation sensitises mice to gallbladder cholesterol crystallisation. Human gallstone patients show coordinately elevated LXRα/ABCG5/ABCG8 correlating with cholesterol saturation (small cohort). |
| An LXR **antagonist is curative** | **Weak.** No selective LXR antagonist or inverse agonist has been tested in a gallstone model. The only supporting datum is baicalin — a non-selective flavonoid that inhibits LXRα and protects mice. Liver-selective inverse agonists exist (SR9243) but were studied in NASH, not lithiasis. |

So the defensible framing is **LXR as an anti-target**: a compound must not
activate it. Pursuing an LXR antagonist as a therapeutic is a research
hypothesis, not an established direction — do not write it up as one.

Two further constraints that follow:

- **An ABCG5/G8-independent lithogenic pathway also exists**, so blocking
  this axis cannot abolish stone formation even if it works.
- **Intestine-restricted LXR agonism is NOT a live alternative here.** It
  was considered and dropped: a literature check found no study testing an
  intestine-targeted LXR agonist for gallstone susceptibility, so there is
  no evidence base to build a selectivity criterion on. Intestinal
  cholesterol absorption does influence biliary supersaturation (via
  NPC1L1), but that argues for a different target, not for this one.

**Isoform note — why LXRβ stays in the target list.** In *mouse* liver,
hepatic ABCG5/G8 induction depends on LXRα and not LXRβ, which would argue
for dropping LXRβ. But in *human* liver LXRβ is expressed at comparable or
higher levels than LXRα, so the rodent logic does not transfer, and both
isoforms directly regulate ABCG5/G8. Isoform-selective chemistry is
genuinely hard — the LBDs are highly homologous and even GW3965 and
BMS-852927 are only β-preferring — so selectivity is a screening criterion
here, never an assumption.

Sources: [Hepatology 2008, LXR activation sensitises to crystallisation](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/hep.22175) ·
[JBC, LXR-stimulated cholesterol excretion requires ABCG5/G8](https://www.jbc.org/article/S0021-9258(19)58234-5/fulltext) ·
[Gastroenterol Res Pract 2020, baicalin and LXRα](https://onlinelibrary.wiley.com/doi/10.1155/2020/1343969) ·
[J Lipid Res, LXRα/ABCG5/ABCG8 in human gallstone patients](https://www.jlr.org/article/S0022-2275(20)42867-6/fulltext) ·
[Hepatology 2016, ABCG5/G8-independent pathway](https://pmc.ncbi.nlm.nih.gov/articles/PMC6037420/) ·
[Repa et al. 2002, ABCG5/G8 are direct LXRα and LXRβ targets](https://pubmed.ncbi.nlm.nih.gov/11901146/?dopt=Abstract) ·
[JCI, hepatic LXRα in cholesterol homeostasis](https://www.jci.org/articles/view/59817)

## Nuclear receptor structure (FXR, LXRα/β, RXRα)

Shared layout: N-terminal **NTD/AF-1** (disordered) · **DBD** (zinc-finger
DNA-binding domain) · flexible **hinge** · C-terminal **LBD**.

What this means operationally:

- **Dock the LBD, never the full-length protein.** The NTD and hinge are
  disordered; the DBD and LBD are not rigidly related. The full-length
  AlphaFold model of FXR scores mean pLDDT 68.8 with six rigid PAE blocks
  and is correctly rejected as a docking substrate.
- **Prefer experimental holo LBDs over predicted ones.** These pockets are
  holo-shaped; an apo or predicted model systematically under-opens them.
- **H12 (the AF-2 helix) is the agonist/antagonist switch.** Agonist
  binding repositions H12 to complete the coactivator (LXXLL) groove.
  Structures with a bound coactivator peptide have H12 pinned in the
  agonist conformation — the right starting point for agonist-directed
  docking, and the wrong one for antagonists.
- **Docking cannot distinguish agonist from antagonist.** Both occupy the
  same pocket. That call needs the H12/coactivator contact pattern and
  ultimately a cell assay.

Druggable sites: the orthosteric pocket, the AF-2 coactivator groove, and
the RXR heterodimer interface.

## MUC5AC

Architecture, N- to C-terminal: **D1-D2-D'-D3** von Willebrand D assembly
region (disulfide-mediated N-terminal multimerisation) · a long **PTS**
region (Pro/Thr/Ser tandem repeats, here 107× / 17× / 34× / 58× copies of
`TTSTTSAP`) with **CysD** subdomains **interleaved** through it · C-terminal
**D4-B-C-CK** cystine-knot dimerisation module.

Three rules that fall out of this:

1. **There is no classical orthosteric pocket.** The target is interface
   disruption of gel assembly — the D3 multimerisation interface and the CK
   dimerisation interface — not orthosteric inhibition.
2. **The PTS/CysD region (1487–4849) is forbidden.** In vivo it is a dense
   O-glycan brush; models show naked backbone. Any pocket found there is a
   deglycosylation artifact. `pockets.py` refuses boxes touching it, and
   `colabfold_input.py` refuses to fold it. These refusals are correct.
3. **Full-length prediction (5654 aa) is not attempted** and should not be.

**MUC5AC is better characterised than commonly assumed.** A recent cryo-EM
series covers the N-terminal assembly region — `9GVJ`/`9GVQ` (28–1483,
2.91 Å), `8QTB`/`8QTV` (D'D3CysD1), `8R1U`/`8R1Z`/`8QSP` (D3 assembly,
several carrying disease-associated SNPs) — plus `8OV0`, an isolated CysD
domain at 1.70 Å. Only the **C-terminal CK module is unsolved**, and it is
the one thing this pipeline predicts.

Known issue: `9GVJ` is a multi-chain assembly, so a single chain covers
only ~47% of the N-terminal domain. Interface work needs the biological
assembly, not chain A. TO CONFIRM: how to wire assembly handling into
`fetch.py`.

## Nomenclature

| Term | Meaning |
|---|---|
| **LBD / DBD** | ligand-binding domain / DNA-binding domain |
| **H12, AF-2** | C-terminal helix whose position encodes agonism |
| **holo / apo** | with / without a bound ligand; apo pockets may be collapsed |
| **PTS** | Pro/Thr/Ser mucin repeat region; disordered, O-glycosylated |
| **CysD** | cysteine-rich mucin subdomain |
| **VWD / CK** | von Willebrand D domain / cystine knot |
| **pLDDT** | per-residue model confidence, 0–100 (local) |
| **PAE** | predicted aligned error, Å (pairwise, inter-domain) |
| **pTM / ipTM** | global fold / interface confidence, 0–1 |
| **CSI** | cholesterol saturation index of bile |
| **SIFTS** | PDB↔UniProt residue mapping (not present in RCSB mmCIF here) |

## Chemotype warning

FXR and LXR ligands are **lipophilic**. Calibration against known actives
shows tropifexor (cLogP 7.28, QED 0.21) and GW3965 (cLogP 8.09, QED 0.16)
**failing** conventional drug-likeness filters that obeticholic acid, CDCA
and T0901317 pass.

Applying a default Ro5/QED gate would discard the validated chemotypes.
`ligands.py` therefore reports which rule each compound breaks rather than
gating silently — and the calibration set is run *first*, so the filter is
tested before the library is.

## What results here can and cannot support

- Docking **ranks poses, not affinities**; scores correlate weakly with
  potency. Output is a prioritised list to assay, nothing more.
- A screening result is meaningless unless the setup first **reproduces the
  native ligand pose** (redock RMSD ≤ 2.0 Å).
- MUC5AC interface predictions are hypotheses about a protein core that is
  glycosylated in reality; glycans may occlude them entirely.
