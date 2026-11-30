# Model genètic de l'asma infantil

**Joel Márquez Álvarez · DSBIO, UPC**

El mòdul genètic genera genotips sintètics estadísticament realistes per a la cohort d'asma infantil d'inici precoç del projecte DSBIO. Implementa un **model generatiu estadístic híbrid basat en haplotips** que combina el mostreig binomial independent en equilibri de Hardy–Weinberg (HWE) per a variants genèticament independents amb el mostreig empíric d'haplotips de referència per als cinc SNPs correlacionats del locus **17q21**. Totes les freqüències al·lèliques i haplotípiques de referència provenen del panell europeu (**EUR**) de **1000 Genomes Phase 3** (503 participants diploides, 1.006 cromosomes faseats). El model base retorna **36 marcadors** per infant: els cinc SNPs en desequilibri de ligamiento (LD) de 17q21, el marcador `rs6967330` de `CDHR3` i 30 SNPs neutres independents.

## Arquitectura seleccionada i justificació científica

El disseny híbrid és una **decisió de modelatge pròpia del projecte**, fonamentada en evidència biològica i metodològica publicada, que equilibra realisme estadístic, interpretabilitat i simplicitat d'implementació.

### Limitacions del model independent

L'enfocament més senzill genera cada SNP de manera independent sota HWE:

$$
G_j \sim \mathrm{Binomial}(2, p_j), \qquad P(G_1, \ldots, G_m) = \prod_{j=1}^{m} P(G_j),
$$

on $p_j$ és la freqüència de l'al·lel comptat del marcador $j$. Aquest model reprodueix les freqüències marginals d'al·lels i genotips esperades en HWE, però assumeix independència entre variants. Quan diversos SNPs d'un mateix locus presenten LD fort, el model independent fracassa a l'hora de reproduir la distribució conjunta observada en poblacions reals i assigna probabilitat elevada a combinacions d'al·lels que no apareixen al panell de referència.

### Evidència biològica de desequilibri de lligament a 17q21

Moffatt et al. (2007) van associar variants del locus 17q21 amb l'asma infantil i amb l'expressió de `ORMDL3`. Posteriorment, **Çalışkan et al. (2013)** van analitzar cinc SNPs de 17q21 en les cohorts COAST i COPSAC —**`rs7216389`**, **`rs9303277`**, **`rs11557467`**, **`rs12936231`** i **`rs2290400`**— i van observar que presenten un desequilibri de lligament gairebé perfecte entre si, fet que va portar els autors a utilitzar `rs7216389` com a marcador representatiu del bloc. Aquesta troballa justifica directament generar les cinc variants conjuntament en lloc d'assumir-ne la independència. [Moffatt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17611496/) · [Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)

### Evidència metodològica per a la simulació basada en haplotips

- **Hendricks et al. (2012)** van comparar diferents mètodes de simulació de regions gèniques, incloent-hi el remostreig d'haplotips, **HapSim** i **HapGen**. Els resultats mostren que el mostreig basat en haplotips de referència conserva els patrons de LD sense el biaix a la baixa observat en HapSim. Tot i que mètodes com HapGen aporten més variabilitat entre rèpliques mitjançant recombinació simulada, el mostreig empíric d'haplotips és una alternativa adequada, transparent i suficient per a un bloc compacte de cinc SNPs. [Hendricks et al., 2012](https://doi.org/10.1371/journal.pone.0040925)
- **Su et al. (2011)** (**HAPGEN2**) proporcionen evidència metodològica addicional a favor de condicionar la simulació en haplotips de referència (com 1000 Genomes) per preservar l'estructura real de LD. Tanmateix, implementar el model complet de Li i Stephens de HAPGEN2 introduiria una complexitat algorísmica innecessària per a l'abast d'aquest projecte. [Su et al., 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3150040/)

## Distinció entre evidència, paràmetres, derivacions i supòsits

| Categoria | Elements en aquest mòdul |
|---|---|
| **Evidència publicada** | Associació de 17q21 amb asma infantil i LD gairebé perfecte entre `rs7216389`, `rs9303277`, `rs11557467`, `rs12936231` i `rs2290400` ([Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/); [Moffatt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17611496/)). Paper funcional de `CDHR3` (`rs6967330`, p.Cys529Tyr) en RV-C i raó de taxes IRR = 1,51 [1,13–2,02] ([Bønnelykke et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24241537/); [Bochkov et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4418890/); [Bønnelykke et al., 2018](https://doi.org/10.1164/rccm.201705-1021OC)). Preservació del LD mitjançant haplotips de referència ([Hendricks et al., 2012](https://doi.org/10.1371/journal.pone.0040925); [Su et al., 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3150040/)). Senyals opcionals a `IL33` (`rs1342326`) i `IL1RL1/IL18R1` (`rs3771166`) ([Moffatt et al., 2010](https://pubmed.ncbi.nlm.nih.gov/20860503/); [Savenije et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24568840/)). |
| **Paràmetres de bases de dades de referència** | Coordenades GRCh37 en cadena positiva, recomptes al·lèlics i genotípics diploides, freqüències dels 10 haplotips faseats de 17q21 i estimacions de LD ($D$, $D'$, $r^2$) extrets dels 503 participants EUR de 1000 Genomes Phase 3 via Ensembl ([1000 Genomes, 2015](https://doi.org/10.1038/nature15393); [Portal Phase 3](https://www.internationalgenome.org/)). |
| **Derivacions matemàtiques** | Distribució genotípica en HWE $((1-p)^2, 2p(1-p), p^2)$; conservació simultània de HWE marginal i de la distribució conjunta en sumar dos haplotips independents $\mathbf{G}_i = H_i^{(1)} + H_i^{(2)}$; distribució producte teòrica sota independència $\pi^{\text{ind}}(h) = \prod_j p_j^{h_j}(1-p_j)^{1-h_j}$; prova exacta de HWE condicionada al recompte al·lèlic ([Wigginton et al., 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/)) i llindar de correlació per transformació de Fisher amb ajust de Bonferroni. |
| **Decisions de modelatge del projecte** | Arquitectura híbrida (bloc haplotípic de 5 SNPs a 17q21 + mostreig binomial independent per a `rs6967330` i SNPs neutres); restringir l'efecte directe de 17q21 en el model d'asma a `rs7216389` per evitar doble comptatge; inclusió de 30 SNPs neutres amb freqüències equiespaiades a $[0{,}05, 0{,}45]$; manteniment del model binomial independent com a *baseline* experimental; manteniment de candidats (`rs1342326`, `rs3771166`) i expressió (`ORMDL3`/`GSDMB`) com a extensions opcionals desactivades per defecte. |
| **Supòsits i limitacions** | El panell EUR de 1000 Genomes es tracta com a panell de referència europeu, no com una mostra demogràficament representativa de tota Europa. S'assumeix població EUR homogènia (sense estratificació subpoblacional ni parentiu en la implementació inicial), independència entre `rs6967330`, SNPs neutres i 17q21, i absència d'haplotips recombinats fora dels 10 observats a EUR. |

## Variants i freqüències del panell de referència (1000 Genomes Phase 3 EUR)

Tots els recomptes corresponen als 503 individus diploides (1.006 cromosomes faseats) del supergrup EUR de 1000 Genomes Phase 3, mapejats a la cadena positiva de GRCh37. Dins del bloc 17q21, l'al·lel comptat de cada marcador és l'al·lel en fase amb l'al·lel de risc `T` de `rs7216389`. [Taula de paràmetres](../../config/genetics.csv) · [Recomptes de referència](../../data/reference/1000g_phase3_eur_genotypes.csv)

| Variant | Gen / locus (GRCh37) | Al·lel comptat (altre) | Còpies / 1.006 | Freqüència EUR | Bloc | Paper en el simulador |
|---|---|---|---:|---:|---|---|
| `rs7216389` | `GSDMB`, chr17:38.069.949 | T (C) | 487 | 48,41 % | 17q21 | Marcador principal de 17q21; contribueix directament al model d'asma |
| `rs9303277` | `IKZF3`, chr17:37.976.469 | C (T) | 487 | 48,41 % | 17q21 | Correlacionat per LD; sense efecte directe propi en l'equació d'asma |
| `rs11557467` | `ZPBP2`, chr17:38.028.634 | G (T) | 495 | 49,20 % | 17q21 | Correlacionat per LD; sense efecte directe propi en l'equació d'asma |
| `rs12936231` | `ZPBP2`, chr17:38.029.120 | C (G) | 488 | 48,51 % | 17q21 | Correlacionat per LD; sense efecte directe propi en l'equació d'asma |
| `rs2290400` | `GSDMB`, chr17:38.066.240 | T (C) | 494 | 49,11 % | 17q21 | Correlacionat per LD; sense efecte directe propi en l'equació d'asma |
| `rs6967330` | `CDHR3`, chr7:105.658.451 | A (G) | 209 | 20,78 % | Independent | Marcador d'entrada per al model intermedi de RV-C |
| `rs1342326` | `IL33`, chr9:6.190.076 | C (A) | 166 | 16,50 % | Independent | Candidat opcional (desactivat per defecte) |
| `rs3771166` | `IL1RL1/IL18R1`, chr2:102.986.222 | G (A) | 601 | 59,74 % | Independent | Candidat opcional (desactivat per defecte) |

Només `rs7216389` entra directament en els models posteriors de sibilàncies i asma dins de 17q21 per evitar el doble comptatge d'efectes correlacionats. Les altres quatre variants de 17q21 podran mostrar associació estadística marginal amb l'asma únicament a través del seu LD amb `rs7216389`.

El README inicial proposava valors provisionals de 0,50 per a `rs7216389-T` i 0,18 per a `rs6967330-A`. Utilitzar les freqüències empíriques d'EUR (48,41 % i 20,78 %) garanteix coherència exacta entre freqüències marginals, haplotips i estimacions de LD. Per a `CDHR3`, aquest ajust fa que la proporció esperada d'homozigots AA passi del 3,24 % al 4,32 %.

## Formulació matemàtica

### Variants genètiques independents

Per a `rs6967330` (`CDHR3`), els candidats opcionals i els $m$ SNPs neutres (per defecte $m = 30$), la dosi al·lèlica de l'individu $i$ al marcador $j$ se simula independentment en HWE:

$$
G_{ij} \sim \mathrm{Binomial}(2, p_j), \qquad P(G_{ij}=0)=(1-p_j)^2,\quad P(G_{ij}=1)=2p_j(1-p_j),\quad P(G_{ij}=2)=p_j^2.
$$

Els 30 SNPs neutres tenen freqüències deterministes als punts mitjans d'intervals iguals dins $[0{,}05, 0{,}45]$, és a dir, $p_k = 0{,}05 + 0{,}40(k-0{,}5)/m$, es generen de manera independent entre si i respecte dels marcadors associats a malaltia, i queden fora de totes les equacions de fenotip. [Paràmetres de simulació](../../config/genetics_settings.csv)

### Variants correlacionades del bloc 17q21

Sigui $\mathcal{H} = \{h_1, \ldots, h_K\} \subset \{0,1\}^5$ el conjunt d'haplotips observats en el panell EUR ($K = 10$) amb probabilitats empíriques $\boldsymbol{\pi} = (\pi_1, \ldots, \pi_K)$ tals que $\sum_{k=1}^K \pi_k = 1$. Per a cada individu $i = 1, \ldots, N$, se sortegen dos haplotips de manera independent i idènticament distribuïda:

$$
H_i^{(1)}, H_i^{(2)} \overset{\mathrm{iid}}{\sim} \mathrm{Categorical}(\boldsymbol{\pi}),
\qquad
\mathbf{G}_i = H_i^{(1)} + H_i^{(2)} \in \{0,1,2\}^5.
$$

Atès que les dues còpies cromosòmiques s'emparellen aleatòriament, cada marcador $j \in \{1,\ldots,5\}$ manté exactament les proporcions marginals de HWE amb freqüència $p_j = \sum_{k=1}^K \pi_k h_{kj}$, alhora que preserva les freqüències haplotípiques conjuntes i els coeficients de LD ($D$, $D'$ i $r^2$) entre tots els parells de SNPs del bloc.

Aquests són els **10 haplotips observats** sobre 1.006 cromosomes EUR (ordre `rs7216389` / `rs9303277` / `rs11557467` / `rs12936231` / `rs2290400`):

| Haplotip | Codificació binària | Recompte EUR | Probabilitat $\pi_k$ |
|---|---|---:|---:|
| `C/T/T/G/C` | `0/0/0/0/0` | 498 | 0,49503 |
| `T/C/G/C/T` | `1/1/1/1/1` | 464 | 0,46123 |
| `C/C/G/C/T` | `0/1/1/1/1` | 15 | 0,01491 |
| `T/T/T/G/T` | `1/0/0/0/1` | 8 | 0,00795 |
| `T/T/G/G/C` | `1/0/1/0/0` | 7 | 0,00696 |
| `T/T/G/C/T` | `1/0/1/1/1` | 6 | 0,00596 |
| `C/C/T/G/C` | `0/1/0/0/0` | 4 | 0,00398 |
| `C/C/G/C/C` | `0/1/1/1/0` | 2 | 0,00199 |
| `T/C/T/G/T` | `1/1/0/0/1` | 1 | 0,00099 |
| `T/C/G/C/C` | `1/1/1/1/0` | 1 | 0,00099 |

Els dos haplotips complementaris `C/T/T/G/C` i `T/C/G/C/T` concentren el **95,63 %** (962 / 1.006) dels cromosomes EUR; les altres 22 combinacions binàries possibles de 5 SNPs no apareixen al panell ($\pi = 0$). En EUR, el LD entre els 10 parells de 17q21 oscil·la entre $r^2 = 0{,}8398$ (`rs7216389`–`rs9303277`) i $r^2 = 0{,}9725$ (`rs11557467`–`rs12936231`), amb $D'$ entre $0{,}9164$ i $1{,}0000$ (mitjanes $\bar{r}^2 = 0{,}9179$, $\bar{D}' = 0{,}9668$). [Configuració d'haplotips](../../config/haplotypes.csv) · [Recomptes faseats](../../data/reference/1000g_phase3_eur_haplotypes.csv)

### Model baseline independent per a comparació experimental

El model binomial independent es conserva com a *baseline* (`model = "independent"`). Fa servir exactament els mateixos 36 SNPs, la mateixa codificació d'al·lels, les mateixes freqüències marginals EUR $p_j$ i la mateixa mida poblacional $N$. Per avaluar també haplotips i LD en fase sense aproximacions addicionals, cada cromosoma del bloc 17q21 s'obté amb $H_{ij}^{(1)}, H_{ij}^{(2)} \overset{\mathrm{iid}}{\sim} \mathrm{Bernoulli}(p_j)$ independents entre loci, de manera que $G_{ij} = H_{ij}^{(1)} + H_{ij}^{(2)} \sim \mathrm{Binomial}(2, p_j)$ exactament i la distribució teòrica sobre $\{0,1\}^5$ és el producte $\pi^{\text{ind}}(h) = \prod_{j=1}^5 p_j^{h_j}(1-p_j)^{1-h_j}$.

### Expressió opcional de `ORMDL3` i `GSDMB`

Quan s'activa explícitament (`include_expression = TRUE`), el logaritme de l'expressió relativa basal se simula com $0{,}20\,G_{17} + \epsilon_1$ per a `ORMDL3` i $0{,}18\,G_{17} + \epsilon_2$ per a `GSDMB`, amb $\epsilon_1, \epsilon_2 \sim \mathcal{N}(0, 0{,}50^2)$ independents i $G_{17}$ igual a `rs7216389_T_dosage`. Són paràmetres il·lustratius basats en el paper eQTL de 17q21 ([Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)) i romanen desactivats per defecte.

## Integració amb els altres mòduls

Des de l'arrel del projecte, en una sessió de R (només requereix R base; paràmetres separats de la lògica a `config/`):

```r
source("R/genetics.R")
set.seed(42)
genetics <- generate_genetics(10000)

# Baseline independent per a experiments comparatius
set.seed(42)
genetics_baseline <- generate_genetics(10000, model = "independent")
```

`generate_genetics(n)` retorna un `data.frame` de $n$ files i 36 columnes enteres (`0`, `1`, `2`), sense columna `id`. Les columnes clau per als mòduls posteriors són:

- `rs7216389_T_dosage`: única dosi de 17q21 utilitzada directament en els models de sibilàncies i asma.
- `rs9303277_C_dosage`, `rs11557467_G_dosage`, `rs12936231_C_dosage`, `rs2290400_T_dosage`: variants correlacionades de 17q21 disponibles per a l'anàlisi de descobriment.
- `rs6967330_A_dosage`: dosi de `CDHR3` per al model intermedi de RV-C.
- `snp_001` a `snp_030`: SNPs neutres independents.

Extensions opcionals i anonimització per al repte de descobriment:

```r
extended <- generate_genetics(
  10000,
  n_neutral = 30,
  candidate = "rs1342326",   # també accepta "rs3771166"
  include_expression = TRUE
)

set.seed(123)
release <- prepare_genetics_release(dataset)
# release$data conté marker_001..marker_036 permutats; release$marker_key es reserva internament
```

[Codi del generador](../../R/genetics.R)

## Validació experimental i comparació amb el baseline

```sh
Rscript --vanilla validation/validate_genetics.R
```

També es pot executar des de RStudio amb `source("validation/validate_genetics.R")` i `run_genetics_validation()` des de l'arrel del projecte. [Script de validació](../../validation/validate_genetics.R)

**Hipòtesi experimental avaluada:** tots dos models (híbrid i baseline independent) reproduiran de manera equivalent les freqüències al·lèliques i genotípiques marginals en HWE, però només el model híbrid basat en haplotips reproduirà l'estructura genètica conjunta (LD per parells i distribució d'haplotips) dins del locus 17q21.

### Comparació principal ($N = 10.000$, llavor 42, 36 marcadors)

| Mètrica | Referència EUR / teòrica | Model híbrid (haplotips) | Baseline independent |
|---|---:|---:|---:|
| MAE freqüència al·lèlica (36 SNPs) | 0 | 0,00250 (0,25 pp) | 0,00237 (0,24 pp) |
| RMSE freqüència al·lèlica (36 SNPs) | 0 | 0,00330 | 0,00296 |
| MAE freqüència genotípica vs. HWE (36 SNPs) | 0 | 0,00301 (0,30 pp) | 0,00306 (0,31 pp) |
| Marcadors amb HWE $p < 0{,}05$ (sense / amb Holm) | — | 0 / 0 | 2 / 0 |
| $r^2$ mitjà en fase a 17q21 (10 parells) | 0,91794 | 0,91789 | 0,00004 |
| $r^2$ mitjà en dosi a 17q21 (10 parells) | 0,91794 | 0,91753 | 0,00005 |
| $|D'|$ mitjà en fase a 17q21 (10 parells) | 0,96676 | 0,96608 | 0,00559 |
| **RMSE matriu LD $r^2$ en fase (10 parells)** | **0** | **0,00217** | **0,91868** |
| **RMSE matriu LD $r^2$ en dosi (10 parells)** | **0** | **0,00249** | **0,91868** |
| **RMSE matriu LD $|D'|$ (10 parells)** | **0** | **0,00171** | **0,96146** |
| **RMSE freqüències haplotípiques (32 haplotips)** | **0** | **0,00024** | **0,11578** |
| **Distància de variació total (TVD) d'haplotips** | **0** | **0,00170** | **0,89591** |
| **Massa en 22 haplotips absents d'EUR** | **0,00 %** | **0,00 %** | **69,19 %** |
| Màxim $|r|$ entre 620 parells independents (llindar 0,03941) | — | 0,04255 (1 parell) | 0,03193 (0 parells) |

[Comparació resumida](../../results/genetics/model_comparison.csv) · [Validació per marcador](../../results/genetics/marker_validation.csv) · [Validació d'haplotips](../../results/genetics/haplotype_validation.csv)

### Freqüències marginals i HWE dels marcadors principals ($N = 10.000$, llavor 42)

| Marcador | Freq. EUR | Sim. híbrid | Genotips 0 / 1 / 2 (híbrid) | $p$ HWE (híbrid) | Sim. independent | $p$ HWE (indep.) |
|---|---:|---:|---|---:|---:|---:|
| `rs7216389-T` | 48,41 % | 48,53 % | 2.664 / 4.966 / 2.370 | 0,562 | 48,49 % | 0,734 |
| `rs9303277-C` | 48,41 % | 48,46 % | 2.658 / 4.992 / 2.350 | 0,952 | 48,47 % | 0,337 |
| `rs11557467-G` | 49,20 % | 49,19 % | 2.584 / 4.995 / 2.421 | 0,952 | 49,62 % | 0,078 |
| `rs12936231-C` | 48,51 % | 48,53 % | 2.642 / 5.010 / 2.348 | 0,779 | 48,87 % | 0,674 |
| `rs2290400-T` | 49,11 % | 49,19 % | 2.573 / 5.016 / 2.411 | 0,734 | 49,06 % | 0,734 |
| `rs6967330-A` | 20,78 % | 20,96 % | 6.278 / 3.253 / 469 | 0,075 | 20,64 % | 0,272 |

### LD per parells dins del bloc 17q21 ($N = 10.000$, llavor 42)

| Parell de SNPs | $r^2$ EUR | $r^2$ híbrid | $r^2$ indep. | $D'$ EUR | $|D'|$ híbrid | $|D'|$ indep. |
|---|---:|---:|---:|---:|---:|---:|
| `rs7216389` – `rs9303277` | 0,8398 | 0,8419 | 0,0001 | 0,9164 | 0,9188 | 0,0113 |
| `rs7216389` – `rs11557467` | 0,8995 | 0,8994 | 0,0000 | 0,9636 | 0,9609 | 0,0053 |
| `rs7216389` – `rs12936231` | 0,8730 | 0,8745 | 0,0000 | 0,9362 | 0,9351 | 0,0035 |
| `rs7216389` – `rs2290400` | 0,9108 | 0,9148 | 0,0000 | 0,9677 | 0,9692 | 0,0019 |
| `rs9303277` – `rs11557467` | 0,9299 | 0,9293 | 0,0000 | 0,9798 | 0,9781 | 0,0072 |
| `rs9303277` – `rs12936231` | 0,9567 | 0,9545 | 0,0000 | 0,9801 | 0,9784 | 0,0036 |
| `rs9303277` – `rs2290400` | 0,9184 | 0,9160 | 0,0000 | 0,9718 | 0,9712 | 0,0020 |
| `rs11557467` – `rs12936231` | 0,9725 | 0,9741 | 0,0002 | 1,0000 | 1,0000 | 0,0142 |
| `rs11557467` – `rs2290400` | 0,9259 | 0,9245 | 0,0000 | 0,9641 | 0,9616 | 0,0016 |
| `rs12936231` – `rs2290400` | 0,9530 | 0,9500 | 0,0000 | 0,9879 | 0,9876 | 0,0052 |

[Taula completa de LD](../../results/genetics/ld_validation.csv)

### Reproducibilitat i sensibilitat a la llavor i a la mida muestral

S'ha verificat determinisme exacte (`identical()`) en repetir la llavor per als dos models, per als candidats opcionals (`rs1342326`, `rs3771166`), per a l'expressió opcional i per a l'anonimització `prepare_genetics_release()`. A més, s'han executat **120 rèpliques** (20 llavors × 3 mides poblacionals × 2 models):

| Model | $N$ | Rèpliques | MAE al·lèlic mitjà (pp) | MAE genotípic mitjà (pp) | RMSE LD $r^2$ | RMSE LD $|D'|$ | TVD haplotips | Massa no EUR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Híbrid | 2.000 | 20 | 0,530 | 0,711 | 0,00820 | 0,00474 | 0,01004 | 0,00 % |
| Independent | 2.000 | 20 | 0,520 | 0,689 | 0,91844 | 0,95303 | 0,89416 | 69,36 % |
| Híbrid | 10.000 | 20 | 0,223 | 0,298 | 0,00377 | 0,00249 | 0,00376 | 0,00 % |
| Independent | 10.000 | 20 | 0,233 | 0,310 | 0,91867 | 0,96114 | 0,89336 | 69,12 % |
| Híbrid | 50.000 | 20 | 0,108 | 0,140 | 0,00160 | 0,00101 | 0,00193 | 0,00 % |
| Independent | 50.000 | 20 | 0,108 | 0,142 | 0,91871 | 0,96426 | 0,89310 | 69,14 % |

Entre les 60 rèpliques del model híbrid es va observar 1 desviació puntual de HWE després d'ajust de Holm i 5 rèpliques amb algun parell independent lleugerament per sobre del llindar aproximat de Bonferroni (en el baseline independent: 3 i 4 rèpliques, respectivament), dins del que s'espera per variabilitat muestral a $\alpha = 0{,}05$.

Els resultats confirmen experimentalment la hipòtesi plantejada: ambdós models convergeixen a la mateixa taxa $\mathcal{O}(N^{-1/2})$ en els errors marginals d'al·lels i genotips, mentre que l'error estructural del model independent (RMSE de LD $r^2 \approx 0{,}919$, TVD d'haplotips $\approx 0{,}893$, 69 % de cromosomes fora dels haplotips EUR) no disminueix en augmentar $N$. El model híbrid redueix tant l'error marginal com l'error de LD i d'haplotips cap a zero a mesura que creix la cohort. [Resultats per llavor](../../results/genetics/seed_sensitivity.csv) · [Comparació amb el panell EUR](../../results/genetics/panel_comparison.csv) · [Figura de validació](../../results/genetics/genetics_validation.png)

### Comparació externa amb cohorts i abast

La comparació amb EUR valida la fidelitat respecte del panell de referència emprat per parametritzar el generador. En cohorts clíniques concretes les freqüències varien: a COAST, Çalışkan et al. (2013) van reportar freqüències de l'al·lel minoritari entre 0,49 i 0,50 per als cinc SNPs de 17q21; per a `rs6967330-A`, Bønnelykke et al. (2018) van observar el 16,7 % a COPSAC2010 i el 15,2 % a COAST, per sota del 20,78 % d'EUR. Mantenir els paràmetres en fitxers CSV separats permet ajustar-los fàcilment si l'equip fa anàlisis de sensibilitat en integrar els mòduls clínic i de malaltia.

El panell EUR de 1000 Genomes s'ha d'interpretar com un panell de referència europeu i no com una mostra demogràficament representativa de tota Europa. L'estratificació poblacional entre subpoblacions europees o ancestries múltiples queda fora de la implementació inicial i es pot considerar com a extensió futura.

## Reproducció dels recomptes de referència

```sh
python data/reference/fetch_genetics_reference.py
```

Requereix Python 3.10 o posterior i connexió a internet. Descarrega la llista de 503 mostres EUR del panell integrat de 1000 Genomes Phase 3, consulta els genotips faseats de cada variant a l'API REST d'Ensembl GRCh37, comprova la coincidència exacta dels recomptes al·lèlics amb les freqüències oficials EUR i desa únicament les taules agregades de genotips i haplotips. Els fitxers CSV de referència ja estan generats per poder executar tota la validació amb R base sense connexió. [Script de recuperació](../../data/reference/fetch_genetics_reference.py) · [Panell de mostres](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel) · [API d'Ensembl GRCh37](https://grch37.rest.ensembl.org/documentation/info/variation)
