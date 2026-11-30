# Model ambiental i clínic de l'asma infantil

**Gonzi · DSBIO, UPC**

Els mòduls ambiental i clínic generen **sis variables binàries** per a la cohort sintètica d'asma infantil d'inici precoç. El mòdul ambiental genera sexe, prematuritat, exposició postnatal al fum de tabac i sensibilització a aeroal·lèrgens. El mòdul clínic genera la detecció de rinovirus C (**RV-C**) i les sibilàncies associades a rinovirus (**HRV-wheezing**) durant els primers tres anys. S'utilitza un **model generatiu condicional** que conserva els objectius marginals i permet que les probabilitats individuals variïn segons el perfil. El diagnòstic posterior d'asma es genera al mòdul de malaltia.

## Arquitectura seleccionada i justificació científica

### Limitacions del model independent

El *baseline* independent genera cada variable binària amb una probabilitat comuna, $Y_i \sim \mathrm{Bernoulli}(q_Y)$. Això reprodueix la proporció marginal esperada $q_Y$, però assigna la mateixa probabilitat a tots els perfils. Per exemple, un 8 % global de prematuritat és compatible tant amb una probabilitat comuna del 8 % com amb probabilitats diferents en nens i nenes. L'arquitectura condicional fa explícita aquesta diferència i recalibra l'intercept perquè es conservi l'objectiu global.

### Dependències ambientals i clíniques

- **Sexe i prematuritat.** En 75.725 parts, Brettell et al. van estimar una OR de **1,13** per a sexe masculí respecte del femení (IC 95 %: 1,06–1,20) per al conjunt de naixements preterme. La mateixa cohort va observar una OR d'1,30 per a la prematuritat espontània i de 0,96 per a la indicada mèdicament. S'adopta l'OR global perquè `preterm` inclou qualsevol naixement abans de les 37 setmanes. Altres poblacions també mostren un excés masculí modest, amb heterogeneïtat entre cohorts. [Brettell et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18783867/) · [Zeitlin et al., 2002](https://pubmed.ncbi.nlm.nih.gov/12351559/)
- **CDHR3 i RV-C.** En una anàlisi conjunta de COPSAC i COAST, l'al·lel A de `rs6967330` es va associar amb més episodis respiratoris amb detecció de RV-C (IRR **1,51**, IC 95 %: 1,13–2,02). Es conserva la dosi al·lèlica com a predictor del primer pas clínic. La taxa d'episodis publicada orienta la magnitud del coeficient en una logística que genera la presència d'almenys un episodi. [Bønnelykke et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29121479/)
- **17q21 i sibilàncies associades a HRV.** Schoettler et al. estimen un HR de **1,46** per còpia de T de `rs7216389` en el grup d'infants identificats com a blancs (IC 95 %: 1,16–1,85), i d'1,08 (0,83–1,40) en el grup identificat com a negre. El primer valor orienta el coeficient per a l'escenari de referència del projecte. Es tracta del temps fins al primer episodi en cohorts nord-americanes, amb efectes que poden variar segons la població. [Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/) · [Schoettler et al., 2025, taula 2](https://rgangnon.org/publication/schoettler-2025/schoettler-2025.pdf)
- **RV-C i sibilàncies associades a HRV.** Sayama et al. estimen una OR ajustada de **1,30** (IC 95 %: 0,88–1,91) per a sibilàncies durant episodis de RV-C respecte d'episodis de RV-A. S'utilitza com a valor provisional, ja que el model compara infants amb i sense detecció de RV-C, i el comparador de l'article és una altra espècie viral. L'interval és compatible amb un efecte nul. [Sayama et al., 2022, taula 3](https://academic.oup.com/ofid/article-pdf/9/10/ofac387/46560019/ofac387.pdf)
- **Sensibilització i sibilàncies associades a HRV.** A COAST, la sensibilització a aeroal·lèrgens va precedir les sibilàncies associades a HRV, amb un HR ajustat de **2,40** (IC 95 %: 1,30–4,30). El coeficient s'orienta amb l'estimació específica per a HRV. El model resumeix la seqüència amb una variable binària de sensibilització en una cohort sense dates individuals d'episodi. [Jackson et al., 2012, taula 1](https://rgangnon.org/publication/jackson-2012/jackson-2012.pdf)

### Extensions opcionals i interpretació

- **Fum postnatal i sensibilització.** A BAMSE, l'exposició als dos mesos es va associar amb sensibilització a aeroal·lèrgens o al·lèrgens alimentaris als quatre anys (OR ajustada **1,28**, IC 95 %: 1,01–1,62). El seguiment posterior va trobar resultats heterogenis segons l'al·lergen. Com que `atopy` representa sensibilització precoç a aeroal·lèrgens, l'OR principal és **1** i l'OR **1,28** es reserva per a sensibilitat. L'exposició postnatal se situa després del naixement i queda fora de l'equació de prematuritat. [Lannerö et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18089631/) · [Thacher et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5063181/)
- **Interacció RV-C × atòpia.** En 716 lactants hospitalitzats per bronquiolitis, l'HR ajustat de RV-C enfront de VRS per a sibilàncies recurrents va ser **3,03** (IC 95 %: 1,20–7,61) amb sensibilització IgE i **1,42** (0,92–2,20) sense sensibilització. La prova global virus × sensibilització va donar $p < 0{,}01$. El contrast $\log(3{,}03/1{,}42)$ defineix un escenari exploratori. El seu exponencial, 2,13, és un quocient derivat d'HR, no una OR d'interacció publicada per al desenllaç del model. L'escenari principal fixa el terme a zero perquè l'estudi tracta sibilàncies recurrents després d'una bronquiolitis hospitalitzada. [Hasegawa et al., 2019, taula 2](https://jamanetwork.com/journals/jamapediatrics/fullarticle/2729181)
- **Altres dependències ambientals.** Els resultats sobre sexe i sensibilització varien amb l'edat i la cohort. CCAAPS va observar un 46 % de nens i un 42 % de nenes amb atòpia als tres anys ($p=0{,}4$). A BAMSE les diferències per a diversos aeroal·lèrgens es documenten des dels quatre anys. La mateixa cohort no va trobar una associació concloent entre prematuritat i sensibilització a inhalants als quatre anys. Aquests dos efectes queden fora de l'escenari principal per al període precoç. [Codispoti et al., taula I](https://med.uc.edu/docs/default-source/environmental-health-docs/research/ccaaps/publications/codispoti-breastfeeding-aeroallergen-sensitization-manuscriptcbb6a22655ba.pdf) · [Melén et al., 2020](https://doi.org/10.1186/s13601-020-00319-w) · [Mitselou et al., 2022](https://doi.org/10.1111/all.15077)

## Distinció entre evidència, paràmetres, derivacions i supòsits

| Categoria | Elements en aquests mòduls |
|---|---|
| **Evidència publicada** | OR global per a sexe i prematuritat, IRR per a CDHR3 i episodis de RV-C, HR per a 17q21 i atòpia en relació amb les sibilàncies per HRV, i OR per a sibilàncies durant episodis de RV-C respecte de RV-A. |
| **Paràmetres de simulació** | Sis objectius marginals configurables. OR d'1,13 per a prematuritat i coeficients logístics clínics orientats per les estimacions publicades. Les estimacions originals i els valors de codi es distingeixen a la taula següent. |
| **Derivacions matemàtiques** | Transformació logit, càlcul de l'intercept a partir de la mitjana de probabilitats i probabilitats condicionals per sexe derivades de l'OR de prematuritat i del 8 % global. |
| **Decisions de modelatge del projecte** | Generació seqüencial de RV-C i sibilàncies. Ús de `rs7216389` com a única dosi de 17q21 en clínica. Ús dels termes fum → atòpia i RV-C × atòpia en escenaris de sensibilitat. |
| **Supòsits i limitacions** | Variables binàries amb una finestra comuna de 0 a 3 anys, efectes additius en logit a l'escenari principal i transport aproximat dels HR, IRR o OR quan la població, el comparador o el desenllaç difereixen. Les fletxes indiquen dependències del model generatiu. |

## Variables i paràmetres de referència

| Variable | Codificació de l'1 | Objectiu marginal | Predictors en el model principal |
|---|---|---:|---|
| `female` | Sexe femení | 50 % | — |
| `preterm` | Naixement abans de 37 setmanes | 8 % | Sexe masculí (`1 - female`) |
| `smoke` | Exposició postnatal al fum ambiental de tabac | 15 % | — |
| `atopy` | Sensibilització precoç a aeroal·lèrgens | 25 % | — |
| `rvc` | Almenys un episodi amb detecció de RV-C | 15 % | `rs6967330_A_dosage` |
| `hrv_wheeze` | Almenys un episodi de sibilàncies associat a qualsevol HRV | 20 % | `rs7216389_T_dosage`, `rvc`, `atopy` |

Els sis percentatges són objectius de treball del simulador. Com a contrast extern, Schoettler et al. van observar un 19,2 % de sibilàncies associades a RV fins als tres anys en el grup identificat com a blanc, amb variació per cohort. El 20 % del projecte representa un escenari proper a aquest ordre de magnitud. Un infant amb `rvc = 0` pot presentar `hrv_wheeze = 1` arran d'un altre rinovirus. Un episodi amb detecció de RV-C també pot cursar sense sibilàncies. [Schoettler et al., 2025, taula 1](https://rgangnon.org/publication/schoettler-2025/schoettler-2025.pdf) · [Sayama et al., 2022](https://academic.oup.com/ofid/article-pdf/9/10/ofac387/46560019/ofac387.pdf)

| Relació | Mesura publicada (IC 95 %) | Paràmetre per defecte al codi |
|---|---|---|
| Sexe masculí → prematuritat | OR 1,13 (1,06–1,20) | `or_male_preterm = 1.13` |
| Fum postnatal → atòpia | OR ajustada 1,28 (1,01–1,62), desenllaç combinat als quatre anys | `or_smoke_atopy = 1` |
| CDHR3 → RV-C | IRR 1,51 (1,13–2,02) per A | `beta_cdhr3 = log(1.51)` |
| 17q21 → HRV-wheezing | HR 1,46 (1,16–1,85) per T en el grup identificat com a blanc | `beta_17q21 = log(1.46)` |
| RV-C → HRV-wheezing | OR ajustada 1,30 (0,88–1,91) en episodis RV-C vs. RV-A | `beta_rvc = log(1.30)` |
| Atòpia → HRV-wheezing | HR ajustat 2,40 (1,30–4,30) | `beta_atopy = log(2.40)` |
| RV-C × atòpia | HR estratificats 3,03 i 1,42. Desenllaç de sibilàncies recurrents després d'hospitalització | `beta_rvc_atopy = 0` |

[Codi ambiental i valors per defecte](../../R/environment.R) · [Codi clínic i valors per defecte](../../R/clinical.R)

## Formulació matemàtica

### Model ambiental

Siguin $F_i$, $P_i$, $S_i$ i $A_i$ les variables `female`, `preterm`, `smoke` i `atopy`. Es generen $F_i \sim \mathrm{Bernoulli}(0{,}50)$ i $S_i \sim \mathrm{Bernoulli}(0{,}15)$ independentment. Els dos resultats condicionals segueixen:

$$
\begin{aligned}
\operatorname{logit}\Pr(P_i=1\mid F_i) &= \alpha_P+\log(1{,}13)(1-F_i),\\
\operatorname{logit}\Pr(A_i=1\mid S_i) &= \alpha_A+\log(\mathrm{OR}_{S\to A})S_i.
\end{aligned}
$$

Amb $\mathrm{OR}_{S\to A}=1$, la sensibilització té una probabilitat comuna de 0,25. Per a la prematuritat, amb meitat de nens i meitat de nenes, una OR d'1,13 i un 8 % global donen probabilitats esperades de **7,55 % en nenes** i **8,45 % en nens**. L'OR representa el canvi de les *odds*. El canvi en probabilitat absoluta depèn del nivell basal.

### Model clínic

Siguin $G_{C,i}$ i $G_{17,i}$ les dosis al·lèliques de `rs6967330-A` i `rs7216389-T`, i $R_i$ i $W_i$ els indicadors `rvc` i `hrv_wheeze`. Primer se simula $R_i$ i després $W_i$:

$$
\begin{aligned}
\operatorname{logit}\Pr(R_i=1\mid G_{C,i}) &= \alpha_R + \beta_C G_{C,i},\\
\operatorname{logit}\Pr(W_i=1\mid G_{17,i},R_i,A_i) &=
\alpha_W+\beta_{17}G_{17,i}+\beta_R R_i+\beta_A A_i+\beta_{RA}R_iA_i.
\end{aligned}
$$

En totes dues etapes la transformació inversa del logit dona la probabilitat de la Bernoulli. Amb $\beta_{RA}=0$, els efectes de RV-C i atòpia són additius en l'escala logit. Quan s'activa la interacció, el multiplicador d'odds associat a RV-C és $\exp(\beta_R)$ amb $A_i=0$ i $\exp(\beta_R+\beta_{RA})$ amb $A_i=1$.

### Calibratge de les probabilitats marginals

Amb els altres coeficients fixats, l'intercept $\alpha$ s'obté amb `uniroot()` a partir de l'equació següent, on $\eta_i$ és la part de la puntuació individual sense intercept i $q$ l'objectiu marginal:

$$
\frac{1}{N}\sum_{i=1}^{N}\operatorname{logit}^{-1}(\alpha+\eta_i)=q.
$$

La prematuritat es calibra amb la composició per sexe de la cohort. RV-C es calibra amb les dosis de CDHR3. Les sibilàncies es calibren després de generar RV-C. Si s'activa un efecte del fum sobre l'atòpia, també es recalibra la sensibilització. La proporció observada després del sorteig binari fluctua al voltant de la mitjana calibrada.

## Integració amb els altres mòduls

Des de l'arrel del projecte, en una sessió de R base amb la configuració genètica del repositori disponible:

```r
source("R/genetics.R")
source("R/environment.R")
source("R/clinical.R")

set.seed(42)
n <- 10000L
genetics <- generate_genetics(n)
genetics$id <- seq_len(n)
environment <- generate_environment(n, id = genetics$id)
clinical <- generate_clinical(genetics, environment)
attr(clinical, "calibration")
```

`generate_environment()` retorna `id`, `female`, `preterm`, `smoke` i `atopy`. `generate_clinical()` retorna `id`, `rvc` i `hrv_wheeze`, amb una taula adjunta de calibratge que conté objectius, intercepts i proporcions esperades i observades. Amb `id` a les dues taules d'entrada, el mòdul clínic alinea les files encara que tinguin ordres diferents. El mòdul de malaltia pot unir les sis variables per `id`.

```r
# Sensibilitat al fum postnatal
environment_smoke <- generate_environment(n, genetics$id, or_smoke_atopy = 1.28)
clinical_smoke <- generate_clinical(genetics, environment_smoke)

# Sensibilitat a la interacció RV-C × atòpia
clinical_interaction <- generate_clinical(
  genetics, environment, beta_rvc_atopy = log(3.03 / 1.42)
)
```

## Validació experimental i comparació amb el baseline

**Hipòtesi experimental avaluada.** Els dos escenaris reprodueixen objectius marginals similars. El model condicional recupera, a més, els efectes programats. El *baseline* independent fixa `or_male_preterm = 1` i els quatre coeficients clínics principals a zero. La comparació fa servir genotips sintètics amb freqüències marginals EUR de `genetics.md` (487 de 1.006 cromosomes per a `rs7216389-T` i 209 de 1.006 per a `rs6967330-A`). Es mostregen les dues dosis amb binomials independents perquè són els únics genotips consumits per aquests mòduls. Aquesta validació comprova els mòduls ambiental i clínic amb entrades sintètiques. [Documentació del mòdul genètic](genetics.md)

### Comparació principal ($N=10.000$, llavor 42)

| Mètrica | Objectiu o paràmetre | Model condicional | Baseline independent |
|---|---:|---:|---:|
| Prematuritat observada | 8,00 % | 7,71 % | 7,60 % |
| RV-C observat | 15,00 % | 15,77 % | 15,81 % |
| HRV-wheezing observat | 20,00 % | 20,45 % | 20,37 % |
| MAE de les sis proporcions marginals (punts percentuals) | 0 | 0,357 | 0,368 |
| OR sexe masculí → prematuritat | 1,13 | 1,141 | 1,000 |
| OR CDHR3 → RV-C | 1,51 | 1,514 | 0,964 |
| OR 17q21 → HRV-wheezing | 1,46 | 1,409 | 0,998 |
| OR RV-C → HRV-wheezing | 1,30 | 1,297 | 0,981 |
| OR atòpia → HRV-wheezing | 2,40 | 2,368 | 0,994 |

Les OR de la taula es recuperen amb regressions logístiques sobre les dades simulades. La regressió de sibilàncies inclou conjuntament `rs7216389_T_dosage`, `rvc` i `atopy`. En l'escenari condicional, la prematuritat observada va ser del **7,24 % en nenes** i del **8,18 % en nens**. La mitjana de probabilitats esperades de RV-C i sibilàncies va ser exactament del 15 % i del 20 % a la precisió numèrica comprovada. També s'ha verificat la reproducció exacta amb una mateixa llavor i l'alineació clínica en reordenar la taula genètica per `id`.

### Sensibilitat a la llavor i a la mida mostral

S'han executat **120 rèpliques** (20 llavors × 3 mides de cohort × 2 models). Cada fila mostra la mitjana de 20 rèpliques. El MAE és l'error absolut mitjà respecte dels sis objectius marginals, en punts percentuals.

| Model | $N$ | MAE marginal (pp) | OR prematuritat per sexe | OR RV-C per CDHR3 | OR sibilàncies per 17q21 | OR sibilàncies per RV-C | OR sibilàncies per atòpia |
|---|---:|---:|---:|---:|---:|---:|---:|
| Condicional | 2.000 | 0,659 | 1,115 | 1,490 | 1,518 | 1,374 | 2,598 |
| Independent | 2.000 | 0,665 | 0,983 | 0,962 | 1,031 | 1,030 | 1,018 |
| Condicional | 10.000 | 0,300 | 1,117 | 1,517 | 1,453 | 1,330 | 2,447 |
| Independent | 10.000 | 0,297 | 0,979 | 1,010 | 0,987 | 1,043 | 1,014 |
| Condicional | 50.000 | 0,134 | 1,133 | 1,528 | 1,470 | 1,310 | 2,398 |
| Independent | 50.000 | 0,143 | 1,000 | 1,018 | 1,005 | 1,009 | 0,996 |

L'error marginal baixa en augmentar la mida de la cohort en tots dos models. A $N=50.000$, les OR del model condicional s'acosten als valors programats, mentre que les del *baseline* es mantenen prop d'1. Les proporcions marginals, per si soles, no distingeixen les dues estructures de dependència.

### Reproducció de la comparació principal

```r
source("R/environment.R")
source("R/clinical.R")

set.seed(42)
n <- 10000L
g <- data.frame(
  id = seq_len(n),
  rs7216389_T_dosage = rbinom(n, 2, 487 / 1006),
  rs6967330_A_dosage = rbinom(n, 2, 209 / 1006)
)

set.seed(42)
e <- generate_environment(n, g$id)
cnd <- generate_clinical(g, e)

set.seed(42)
e0 <- generate_environment(n, g$id, or_male_preterm = 1)
ind <- generate_clinical(g, e0, beta_cdhr3 = 0, beta_17q21 = 0,
                         beta_rvc = 0, beta_atopy = 0)

attr(cnd, "calibration")
attr(ind, "calibration")
```

### Comparació externa amb cohorts i abast

La recuperació dels coeficients confirma el comportament del simulador. La comparació amb les cohorts requereix coincidència de definició, edat, població i escala estadística. En particular, l'OR del model per a CDHR3 i RV-C és una aproximació orientada per una IRR, igual que les OR de 17q21 i atòpia parteixen d'HR. L'efecte de RV-C sobre sibilàncies i la interacció amb atòpia són sensibles al comparador i al fenotip estudiat. El simulador representa perfils i associacions agregats per infant i el seu ús és la generació de cohorts sintètiques. [Bønnelykke et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29121479/) · [Schoettler et al., 2025](https://rgangnon.org/publication/schoettler-2025/schoettler-2025.pdf) · [Jackson et al., 2012](https://rgangnon.org/publication/jackson-2012/jackson-2012.pdf) · [Hasegawa et al., 2019](https://jamanetwork.com/journals/jamapediatrics/fullarticle/2729181)
