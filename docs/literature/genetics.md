# Model genètic de l'asma infantil

**Joel Márquez Álvarez · DSBIO, UPC**

El mòdul genera els genotips d'una cohort sintètica amb freqüències de referència europees. El model base retorna 33 marcadors per infant. Inclou un marcador principal de 17q21, un marcador correlacionat del mateix locus, un marcador de `CDHR3` i 30 SNPs sintètics independents.

## Variants i evidència

He estimat les freqüències de l'al·lel comptat a partir dels 503 participants diploides del grup EUR de 1000 Genomes Phase 3. Les coordenades i els al·lels corresponen a la cadena positiva de l'assemblatge GRCh37. Un al·lel comptat amb freqüència superior al 50 % és majoritari en aquest panell. [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3) · [Article del consorci](https://pubmed.ncbi.nlm.nih.gov/26432245/)

| Variant | Locus | Al·lel comptat | Còpies sobre 1.006 | Freqüència | Paper en el model |
|---|---|:---:|---:|---:|---|
| rs7216389 | GSDMB / ORMDL3, 17q21 | T | 487 | 48,41 % | Marcador principal de 17q21 |
| rs2305480 | GSDMB, 17q21 | G | 537 | 53,38 % | Marcador correlacionat amb rs7216389 |
| rs6967330 | CDHR3, cromosoma 7 | A | 209 | 20,78 % | Marcador de CDHR3 per al model intermedi |
| rs1342326 | Regió propera a IL33 | C | 166 | 16,50 % | Candidat opcional |
| rs3771166 | Regió IL1RL1 / IL18R1 | G | 601 | 59,74 % | Candidat opcional |

- **17q21.** Moffatt i col·laboradors van associar variants del locus amb l'asma infantil i amb l'expressió d'ORMDL3. Çalışkan i col·laboradors van estudiar la interacció entre rs7216389 i les sibilàncies associades al rinovirus. Les estimacions depenen de l'exposició i la cohort. El GWAS de GABRIEL també va trobar una associació entre rs2305480 i l'asma d'inici infantil. Al simulador, rs2305480 pot resultar associat al fenotip per la seva correlació amb rs7216389. El model reserva l'efecte de 17q21 a rs7216389. [Moffatt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17611496/) · [Çalışkan et al., 2013](https://pubmed.ncbi.nlm.nih.gov/23534543/) · [Moffatt et al., 2010](https://pubmed.ncbi.nlm.nih.gov/20860503/)
- **CDHR3.** El GWAS de Bønnelykke i col·laboradors va estudiar asma infantil amb exacerbacions greus. En un estudi posterior, cada còpia de rs6967330-A es va associar amb una raó de taxes de 1,51 (IC del 95 % de 1,13 a 2,02) per a episodis respiratoris amb detecció de RV-C. Aquesta raó de taxes es registra com a evidència per al mòdul ambiental. Els coeficients de les probabilitats d'episodi i d'asma els calibra l'equip als mòduls corresponents. [Bønnelykke et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24241537/) · [Bønnelykke et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6005238/)
- **IL33 i IL1RL1.** GABRIEL va detectar senyals a rs1342326, prop d'IL33, i rs3771166, a la regió IL1RL1 / IL18R1. Una anàlisi de dues cohorts de naixement va associar rs1342326 amb sibilàncies persistents i va trobar senyals per a altres variants d'IL1RL1. El generador permet afegir un dels dos candidats per explorar una ampliació del panell. Aquesta ampliació només genera el genotip. [Moffatt et al., 2010](https://pubmed.ncbi.nlm.nih.gov/20860503/) · [Savenije et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24568840/)

El README proposava inicialment 0,50 per a rs7216389-T i 0,18 per a rs6967330-A. He fet servir les freqüències empíriques del panell per mantenir el mateix origen per a les freqüències marginals i conjuntes. Per a CDHR3, el canvi fa que la proporció esperada d'homozigots AA passi del 3,24 % al 4,32 %. [Taula de paràmetres](../../config/genetics.csv)

## Model de generació

**Equilibri de Hardy–Weinberg.** Per a un marcador amb freqüència al·lèlica $p$, la dosi $G$ és el nombre de còpies de l'al·lel comptat. Les probabilitats per a $G=0,1,2$ són $(1-p)^2$, $2p(1-p)$ i $p^2$, respectivament. El generador fa servir una binomial de mida dos per a CDHR3, els candidats i els marcadors sintètics. Per a 17q21, cada infant rep dos haplotips mostrejats de manera independent del mateix conjunt. Això conserva l'equilibri de Hardy–Weinberg a cada SNP, amb dependència entre els dos SNPs en el mateix cromosoma.

**Desequilibri de lligament a 17q21.** He creuat la fase dels dos SNPs per persona i per còpia del cromosoma. Aquests són els quatre haplotips en l'ordre rs7216389 / rs2305480.

| Haplotip | Recompte EUR | Probabilitat |
|---|---:|---:|
| C/A | 466 | 0,46322 |
| C/G | 53 | 0,05268 |
| T/A | 3 | 0,00298 |
| T/G | 484 | 0,48111 |

En aquest bloc, $D=P(T,G)-P(T)P(G)$ val 0,22270. En dividir $D$ pel màxim compatible amb les marginals, s'obté $D'=0{,}98679$. La correlació al·lèlica al quadrat és $r^2=D^2/[p_T(1-p_T)p_G(1-p_G)]=0{,}79801$. La combinació T/A és poc freqüent en el panell i la dosi d'un dels marcadors permet predir bona part de la variació de l'altre. [Configuració d'haplotips](../../config/haplotypes.csv) · [Recomptes faseats](../../data/reference/1000g_phase3_eur_haplotypes.csv)

**SNPs sintètics.** La configuració base reparteix 30 freqüències als punts mitjans d'intervals iguals entre 0,05 i 0,45. Amb $m$ SNPs, la freqüència del marcador $i$ és $0{,}05 + 0{,}40(i-0{,}5)/m$. Es generen independentment dels altres marcadors i el model d'asma ha de deixar les seves dosis fora de l'equació. Les associacions marginals que apareguin en mostres finites es podran estudiar com a falsos positius. [Paràmetres de simulació](../../config/genetics_settings.csv)

**Expressió opcional.** Quan s'activa, el logaritme de l'expressió relativa d'ORMDL3 és $0{,}20G_{17}+\epsilon_1$ i el de GSDMB és $0{,}18G_{17}+\epsilon_2$. Cada error segueix una normal amb mitjana zero i desviació estàndard 0,50. Són paràmetres il·lustratius per representar la relació entre genotip i expressió basal. El disseny manté l'expressió desactivada en el model base i reserva l'efecte de 17q21 a la dosi genètica. [Çalışkan et al., 2013](https://pubmed.ncbi.nlm.nih.gov/23534543/) · [Paràmetres de simulació](../../config/genetics_settings.csv)

## Integració amb els altres mòduls

Des de l'arrel del projecte, en una sessió de R.

```r
source("R/genetics.R")
set.seed(42)
genetics <- generate_genetics(10000)
```

La funció retorna un `data.frame` amb una fila per infant i sense columna d'identificació. `rs7216389_T_dosage` és la dosi per al model de sibilàncies i el d'asma. `rs6967330_A_dosage` és la dosi per al model intermedi de RV-C. `rs2305480_G_dosage` també queda disponible per a l'anàlisi de descobriment. Totes les dosis són enters entre 0 i 2. L'equip ha de conservar l'ordre de les files quan uneixi els mòduls. [Codi del generador](../../R/genetics.R)

```r
extended <- generate_genetics(
  10000,
  n_neutral = 30,
  candidate = "rs1342326",
  include_expression = TRUE
)
```

El paràmetre `candidate` també accepta `"rs3771166"`. Per preparar el fitxer final per a l'altre grup, `prepare_genetics_release(dataset)` reordena i reanomena tots els marcadors amb el mateix format `marker_001`, i conserva les files i les columnes no genètiques. Es pot donar a l'altre grup `release$data` i guardar `release$marker_key` amb la documentació interna. Per reproduir la correspondència cal tornar a fixar la mateixa llavor abans de la crida.

## Validació executada

```sh
Rscript --vanilla validation/validate_genetics.R
```

Des de la consola de RStudio també es pot executar amb `source("validation/validate_genetics.R")` i `run_genetics_validation()` amb l'arrel del projecte com a directori de treball.

He comparat les freqüències observades amb les esperades i he calculat la prova exacta de Hardy–Weinberg condicionada al recompte al·lèlic, amb ajust de Holm. Per a 17q21 he calculat $D$, $D'$ i $r^2$ a partir dels haplotips simulats, i també $r^2$ a partir de les dosis. El llindar de cribratge de les correlacions entre marcadors independents es calcula amb la transformació de Fisher i la correcció de Bonferroni per parells. [Wigginton et al., 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/) · [Script de validació](../../validation/validate_genetics.R)

| Marcador | Freq. objectiu | Freq. simulada | Genotips 0 / 1 / 2 | Valor p exacte HWE |
|---|---:|---:|---|---:|
| rs7216389-T | 48,41 % | 48,43 % | 2.648 / 5.019 / 2.333 | 0,645 |
| rs2305480-G | 53,38 % | 53,31 % | 2.184 / 4.971 / 2.845 | 0,888 |
| rs6967330-A | 20,78 % | 20,96 % | 6.278 / 3.253 / 469 | 0,075 |

En la simulació de 10.000 infants amb llavor 42, cap dels 33 marcadors va donar un valor p de Hardy–Weinberg inferior a 0,05 després de l'ajust de Holm. El $r^2$ dels haplotips va ser 0,79938 davant del 0,79801 de referència. La correlació absoluta més alta entre els 527 parells independents va ser 0,04255, per sobre del llindar aproximat de 0,03902. En 6 de les 60 rèpliques hi va haver algun parell per sobre d'aquest llindar i en una rèplica es va observar una desviació de Hardy–Weinberg després de l'ajust. He mantingut totes les llavors per mostrar la variabilitat que apareix amb el mostreig. [Freqüències i HWE](../../results/genetics/marker_validation.csv) · [LD i correlacions](../../results/genetics/ld_validation.csv) · [Resultats per llavor](../../results/genetics/seed_sensitivity.csv)

| Infants per rèplica | Rèpliques | Error absolut mitjà de la freqüència, en punts percentuals | Rang de $r^2$ en fase |
|---:|---:|---:|---:|
| 2.000 | 20 | 0,518 | 0,777 a 0,817 |
| 10.000 | 20 | 0,226 | 0,789 a 0,807 |
| 50.000 | 20 | 0,106 | 0,793 a 0,800 |

Els resultats recuperen les freqüències i el LD especificats, i l'error de freqüència baixa quan augmenta la mostra. També he comprovat els dos candidats opcionals, l'expressió i la correspondència dels marcadors després de reanomenar-los. [Figura de validació](../../results/genetics/genetics_validation.png) · [Comparació amb el panell](../../results/genetics/panel_comparison.csv)

### Comparació amb cohorts i abast

La comparació amb EUR avalua l'ajust a la referència que he fet servir per parametritzar el model. Com a contrast, Çalışkan et al. van trobar freqüències de l'al·lel minoritari entre 0,49 i 0,50 als cinc marcadors de 17q21 que van estudiar a COAST. Per a rs6967330-A, Bønnelykke et al. van publicar el 16,7 % en COPSAC2010 i el 15,2 % en COAST, per sota del 20,78 % d'EUR. Les diferències entre mostres fan útil mantenir aquesta freqüència configurable quan l'equip calibra el mòdul clínic. Les associacions amb l'asma i els efectes marginals es podran comprovar quan s'integrin els mòduls clínic i de malaltia. [Çalışkan et al., taula 1](https://www.nejm.org/doi/full/10.1056/NEJMoa1211592) · [Bønnelykke et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6005238/)

El model representa EUR com una població sintètica amb una única distribució de freqüències. Això deixa fora les diferències entre els grups dins d'EUR, el parentiu i el LD més enllà dels dos marcadors de 17q21. Els SNPs sintètics fan possible estudiar falsos positius i la recuperació de senyals en una tasca docent de mida reduïda.

## Reproducció dels recomptes de referència

```sh
python data/reference/fetch_genetics_reference.py
```

El script requereix Python 3.10 o posterior amb connexió a internet. Selecciona les mostres EUR del panell integrat, recupera els genotips faseats de cada SNP via Ensembl en GRCh37 i comprova els recomptes al·lèlics contra les freqüències publicades a l'API. Desa només els recomptes agregats. Els CSV de referència ja estan disponibles per executar la validació amb R base. [Script de recuperació](../../data/reference/fetch_genetics_reference.py) · [Panell de mostres](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel) · [API d'Ensembl GRCh37](https://grch37.rest.ensembl.org/documentation/info/variation)
