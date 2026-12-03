# Model de malaltia de l'asma infantil

**Bala · DSBIO, UPC**

El mòdul de malaltia genera el diagnòstic sintètic d'**asma infantil d'inici precoç** (avaluada al voltant dels 4–7 anys, precedida o no per sibilàncies associades a rinovirus durant els primers tres anys de vida) a partir de les variables genètiques, ambientals i clíniques produïdes pels mòduls previs. Implementa un **model logístic d'una sola equació** parametritzat directament amb les *odds ratios* (OR) publicades a la literatura, incloent-hi la interacció gen-ambient **17q21 × HRV-wheezing** i un calibratge automàtic de l'intercept cap a una prevalença poblacional europea del **9 %**. La implementació en R base defineix una classe S3 (`disease_model`) compatible de manera nativa amb la funció genèrica `predict()` sense recórrer a cadenes condicionals `if`/`else`.

## Arquitectura seleccionada i justificació científica

El disseny busca la màxima simplicitat d'arquitectura i de codi sense sacrificar coherència biològica ni rigor estadístic. Atès que les dependències entre variants correlacionades (`17q21`) i els passos intermedis (`CDHR3 → RV-C → HRV-wheezing` i `atòpia → HRV-wheezing`) ja es modelen als mòduls genètic, ambiental i clínic, el mòdul de malaltia adopta una **única equació logística condicional** sobre cinc predictors principals i una interacció $G \times E$.

### Limitacions del model additiu (*baseline*) i dels esquemes basats en condicionals

Una primera alternativa habitual en exercicis de simulació consisteix a codificar regles manuals encadenades amb `if`/`ifelse` per assignar probabilitats segons combinacions de factors de risc. Aquest enfocament escala malament (amb 5 variables binàries o ordinals apareixen desenes de combinacions), és propens a errors i impedeix reutilitzar el model com un predictor estàndard en R. Construir un objecte S3 basat en `model.matrix()` permet avaluar qualsevol perfil nou directament amb `predict(model, newdata, type = "response" | "link" | "class")`.

D'altra banda, el *baseline* estrictament additiu (`include_interaction = FALSE`) combina les mateixes cinc variables sense terme d'interacció. Tot i que reprodueix la prevalença global del 9 % i els efectes marginals de cada factor, imposa que l'efecte de `rs7216389` (`17q21`) sigui idèntic en infants amb i sense sibilàncies per rinovirus. Aquest supòsit contradiu la troballa distintiva de Çalışkan et al. (2013), on el risc conferit per `17q21` s'amplifica fortament en presència de sibilàncies associades a HRV. [Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)

### Selecció de variables incloses i evidència publicada

Cada variable inclosa a l'equació de malaltia disposa d'evidència replicada, significació estadística clara i correspondència directa amb les columnes generades a `R/genetics.R`, `R/environment.R` i `R/clinical.R`:

- **`rs7216389_T_dosage` (locus 17q21 / *GSDMB–ORMDL3*).** Moffatt et al. (2007) van identificar 17q21 com el principal locus associat a l'asma infantil en estudis GWAS. Una metaanàlisi posterior de 10 estudis (7.797 casos i 38.757 controls) va estimar una OR pediàtrica d'**1,41** (IC 95 %: 1,34–1,49; $p < 10^{-5}$), pràcticament idèntica en població europea (OR 1,41; IC 95 %: 1,33–1,49). S'adopta una OR additiva d'**1,40** per còpia de l'al·lel `T`. [Moffatt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17611496/) · [Qu et al., 2016/2018](https://pubmed.ncbi.nlm.nih.gov/28004907/)
- **`hrv_wheeze` (sibilàncies associades a HRV entre 0 i 3 anys).** Una metaanàlisi longitudinal de 15 estudis va trobar que presentar sibilàncies per rinovirus abans dels 3 anys duplica el risc posterior de sibilàncies/asma (RR **2,00**, IC 95 %: 1,62–2,49; $p < 0{,}001$). A la cohort d'alt risc COAST, Çalışkan et al. van reportar una OR més extrema de 5,2 (IC 95 %: 2,8–9,9). Per representar població general europea sense inflació de cohort d'alt risc, s'adopta el valor conservador **OR = 2,00** com a aproximació logística del risc relatiu publicat. [Liu et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28373249/) · [Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)
- **Interacció `rs7216389_T_dosage:hrv_wheeze` ($G \times E$).** A COAST, Çalışkan et al. van observar una interacció significativa entre el genotip de 17q21 i les sibilàncies per HRV ($p_{\text{int}} = 0{,}004$), replicada a COPSAC: l'OR conjunta per a `TT` + HRV-wheezing va ser de 26,1 (IC 95 %: 5,1–133) enfront d'una OR de 0,8 (0,2–2,4) en absència de sibilàncies per HRV, amb efectes marginals d'OR 2,3 (`TT`) i 5,2 (`HRV`). Com que la mostra era petita i d'alt risc (IC molt ample), en lloc d'extrapolar literalment l'OR = 26,1 s'adopta un multiplicador conservador **OR = 1,80** per al·lel `T` ($\beta_{GH} = \log(1{,}80) \approx 0{,}588$), situat al centre del rang recomanat ($\beta_{GH} \in [0{,}4,\;0{,}8]$). [Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)
- **`atopy` (sensibilització precoç a aeroal·lèrgens).** L'atòpia és un factor clínic consolidat que precedeix les sibilàncies virals (a COAST, HR 1,9 [1,2–3,1] per a sibilàncies virals i HR 2,40 específic per a HRV). Atès que `atopy` ja incrementa el risc de `hrv_wheeze` a `R/clinical.R`, s'hi assigna una OR directa conservadora d'**1,70** (dins del rang 1,5–2,0) perquè contribueixi al risc d'asma sense eclipsar la interacció genètica–viral. [Jackson et al., 2012](https://rgangnon.org/publication/jackson-2012/jackson-2012.pdf)
- **`smoke` (exposició postnatal al fum ambiental de tabac).** Una metaanàlisi sistemàtica de 93 estudis va quantificar una associació molt precisa amb l'asma diagnosticada per metge: OR **1,24** (IC 95 %: 1,20–1,28), coherent amb la revisió global del 2025 (OR 1,21). S'adopta **OR = 1,24**. [He et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32667747/) · [Zhou & Tang, 2025](https://pubmed.ncbi.nlm.nih.gov/39833735/)
- **`preterm` (naixement preterme, < 37 setmanes).** Una metaanàlisi de dades individuals de 147.252 infants europeus va estimar una OR d'**1,40** (IC 95 %: 1,18–1,67) per a asma en edat escolar, coherent amb la metaanàlisi global del 2025 (OR 1,49). S'adopta **OR = 1,40**. [Sonnenschein-van der Voort et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24529685/) · [Zhou & Tang, 2025](https://pubmed.ncbi.nlm.nih.gov/39833735/)
- **Prevalença objectiu del fenotip.** La metaanàlisi global de 164 estudis (1.547.404 infants) estima una prevalença d'asma infantil a Europa al voltant del **9 %**. Aquest valor defineix l'objectiu de calibratge marginal del simulador (`target_prevalence = 0.09`). [Zhou & Tang, 2025](https://pubmed.ncbi.nlm.nih.gov/39833735/)

### Variables excloses de l'equació d'asma

Per mantenir el model simple i evitar doble comptatge o col·linealitat, les variables restants es classifiquen en dos grups:

1. **Variables presents al conjunt de dades compartit però excloses de l'equació directa d'asma:**
   - **Quatre variants correlacionades de 17q21 (`rs9303277`, `rs11557467`, `rs12936231`, `rs2290400`):** presenten un desequilibri de lligament gairebé perfecte amb `rs7216389` ($r^2 \in [0{,}84,\;0{,}97]$ a 1000 Genomes EUR). Incloure-les provocaria col·linealitat i doble comptatge de l'efecte de 17q21; es conserven al dataset perquè els altres grups observin el bloc de LD real. [Documentació genètica](genetics.md)
   - **`rs6967330_A_dosage` (*CDHR3*) i `rvc` (rinovirus C):** el seu mecanisme biològic està demostrat sobre l'entrada viral de RV-C (Bochkov et al., 2015) i els episodis respiratoris per RV-C (IRR 1,51; Bønnelykke et al., 2018), ruta que ja està implementada a `R/clinical.R` (`rs6967330 → rvc → hrv_wheeze`). L'OR publicada de *CDHR3* (~1,41) correspon específicament a asma amb exacerbacions greus recurrents (Bønnelykke et al., 2014), no a asma infantil general; afegir-hi un efecte directe duplicaria parcialment la via mediada. [Bønnelykke et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24241537/) · [Bochkov et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4418890/) · [Bønnelykke et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29121479/)
   - **`female` (sexe):** es conserva com a covariable demogràfica (ja vinculada a prematuritat a `R/environment.R`), però no entra directament a l'equació d'asma en no disposar d'una OR específica seleccionada al marc d'evidència del projecte.
   - **30 SNPs neutres (`snp_001`–`snp_030`):** tenen efecte nul ($\text{OR} = 1$) per disseny i serveixen com a controls negatius per al repte de descobriment.
2. **Variables de la literatura descartades del simulador:**
   - **`IL33` (`rs1342326`) i `IL1RL1` (`rs3771166`):** candidats opcionals desactivats per defecte a `R/genetics.R` sense coeficient assignat a `config/genetics.csv`.
   - **Expressió d'`ORMDL3` / `GSDMB`:** desactivada per defecte a `R/genetics.R`; `rs7216389` actua com a eQTL d'aquests gens (risc de doble comptatge) i les magnituds publicades corresponen a *fold-changes* *in vitro* en PBMCs, no a OR clíniques d'asma.
   - **Lactància materna, humitat/floridura, obesitat, mascotes/llar d'infants i biomarcadors immunològics (FeNO, IgE, eosinòfils, interferó):** absents dels mòduls previs i descartats per simplicitat o per evidència atenuada amb l'edat, predominantment transversal, confusió residual o forta dependència d'edat i estat infecciós.

## Distinció entre evidència, paràmetres, derivacions i supòsits

| Categoria | Elements en aquest mòdul |
|---|---|
| **Evidència publicada** | OR pediàtrica de `rs7216389` ([Qu et al., 2016/2018](https://pubmed.ncbi.nlm.nih.gov/28004907/); [Moffatt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17611496/)), RR longitudinal de `HRV-wheezing` ([Liu et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28373249/)), interacció `17q21 × HRV` ([Çalışkan et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755952/)), OR de fum ambiental ([He et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32667747/)), OR de prematuritat ([Sonnenschein-van der Voort et al., 2014](https://pubmed.ncbi.nlm.nih.gov/24529685/)) i prevalença europea del 9 % ([Zhou & Tang, 2025](https://pubmed.ncbi.nlm.nih.gov/39833735/)). |
| **Paràmetres de simulació** | Sis *odds ratios* emmagatzemades a `config/disease.csv` (`1,40`, `2,00`, `1,80`, `1,70`, `1,24`, `1,40`) i prevalença objectiu marginal `target_prevalence = 0,09`. |
| **Derivacions matemàtiques** | Conversió de cada OR a coeficient log-odds $\beta_j = \log(\mathrm{OR}_j)$, transformació inversa del logit $\operatorname{logit}^{-1}(\eta_i)$, càlcul numèric de l'intercept $\beta_0$ mitjançant `uniroot()` i OR estratificada de 17q21 en presència de sibilàncies ($\mathrm{OR}_G \cdot \mathrm{OR}_{GH} = 1{,}40 \times 1{,}80 = 2{,}52$). |
| **Decisions de modelatge del projecte** | Model logístic únic implementat com a classe S3 `disease_model` compatible amb `predict()`; adopció d'una interacció conservadora ($\mathrm{OR}_{GH} = 1{,}80$) enfront de l'estimació extrema de COAST; exclusió d'efectes directes per a `rs6967330`, `rvc`, `female` i tags de 17q21; manteniment del model purament additiu (`include_interaction = FALSE`) com a *baseline* experimental. |
| **Supòsits i limitacions** | Model additiu en l'escala logit excepte per `17q21 × HRV`; transport aproximat d'RR a OR per a `hrv_wheeze`; OR directa d'`atopy` fixada de manera conservadora (`1,70`); absència de dependències no lineals o efectes de dosis dominants/recessius (codificació additiva `0/1/2` per a `rs7216389`); les associacions simulades reprodueixen riscos estadístics i no demostren causalitat clínica per si soles. |

## Variables i paràmetres de referència

| Terme del model | Codificació | Mesura publicada (IC 95 %) | OR al codi | $\beta = \log(\mathrm{OR})$ | Estat |
|---|---|---|---:|---:|---|
| `rs7216389_T_dosage` | 0 / 1 / 2 còpies de T | OR 1,41 (1,34–1,49) | **1,40** | 0,3365 | Publicat |
| `hrv_wheeze` | 0 / 1 (0–3 anys) | RR 2,00 (1,62–2,49) | **2,00** | 0,6931 | Aproximació publicada |
| `rs7216389_T_dosage:hrv_wheeze` | Producte (0 / 1 / 2) | $p_{\text{int}} = 0{,}004$; derivada ~2,18 | **1,80** | 0,5878 | Derivat conservador |
| `atopy` | 0 / 1 | Rang conservador 1,50–2,00 | **1,70** | 0,5306 | Supòsit calibrat |
| `smoke` | 0 / 1 | OR 1,24 (1,20–1,28) | **1,24** | 0,2151 | Publicat |
| `preterm` | 0 / 1 (< 37 setmanes) | OR 1,40 (1,18–1,67) | **1,40** | 0,3365 | Publicat |

[Taula de paràmetres de malaltia](../../config/disease.csv) · [Codi del model de malaltia](../../R/disease.R) · [Script generador del dataset](../../R/generate_dataset.R)

## Formulació matemàtica i procediment d'implementació

### Equació logística i generació del fenotip

Per a cada infant $i = 1, \ldots, N$, siguin $G_{17,i} \in \{0, 1, 2\}$ la dosi `rs7216389_T_dosage` i $W_i, A_i, S_i, P_i \in \{0, 1\}$ les variables `hrv_wheeze`, `atopy`, `smoke` i `preterm`. El predictor lineal en escala log-odds és:

$$
\eta_i = \beta_0 + \beta_G G_{17,i} + \beta_H W_i + \beta_{GH}(G_{17,i} \cdot W_i) + \beta_A A_i + \beta_S S_i + \beta_P P_i,
$$

amb $\beta_j = \log(\mathrm{OR}_j)$ per a cada terme actiu (al *baseline* additiu es fixa $\beta_{GH} = 0$). La probabilitat individual de desenvolupar asma infantil s'obté aplicant la funció logística inversa:

$$
p_i = \Pr(Y_i = 1 \mid \mathbf{x}_i) = \operatorname{logit}^{-1}(\eta_i) = \frac{1}{1 + e^{-\eta_i}}.
$$

Per a la **generació de la cohort sintètica**, l'estat de malaltia es mostreja estocàsticament segons una distribució de Bernoulli, $Y_i \sim \mathrm{Bernoulli}(p_i)$, preservant la variabilitat biològica pròpia d'una malaltia complexa. Per a la **predicció determinista** sobre nous pacients (`type = "class"`), s'assigna $\hat{Y}_i = \mathbb{I}(p_i \ge \tau)$ amb llindar configurable $\tau$ (per defecte $\tau = 0{,}5$).

### Calibratge automàtic de l'intercept

Com que les covariables tenen prevalences marginals diferents de zero i efectes positius, fixar $\beta_0 = \operatorname{logit}(0{,}09)$ produiria una prevalença simulada molt superior al 9 %. Amb tots els coeficients $\beta_j$ fixats, l'intercept $\beta_0$ es resol numèricament amb `stats::uniroot()` fins a satisfer:

$$
\frac{1}{N} \sum_{i=1}^{N} \operatorname{logit}^{-1}\!\left(\beta_0 + \eta_i^{(-\beta_0)}\right) = q_{\text{asma}}, \qquad q_{\text{asma}} = 0{,}09.
$$

A la cohort principal ($N = 10.000$, llavor 42), aquest procediment calibra $\beta_0 = -3{,}360$ per al model amb interacció i $\beta_0 = -3{,}071$ per al *baseline* additiu, garantint una probabilitat esperada exactament del 9,00 % abans del sorteig binari.

### Procediment en R base (`predict.disease_model`)

El mòdul `R/disease.R` separa completament els paràmetres (`config/disease.csv`) de la lògica i ofereix una interfície mínima de cinc funcions:

1. **`create_disease_model()`** valida la fórmula i les OR, transforma $\beta_j = \log(\mathrm{OR}_j)$, calibra $\beta_0$ si es facilita una cohort de referència i retorna un objecte S3 de classe `"disease_model"`.
2. **`build_asthma_model()`** carrega `config/disease.csv` i construeix directament la fórmula a partir dels termes actius (`include_interaction = TRUE` o `FALSE`), permetent sobreescriure qualsevol OR en anàlisis de sensibilitat.
3. **`predict.disease_model(object, newdata, type)`** construeix la matriu de disseny `X <- model.matrix(object$terms, data = newdata)` i calcula `eta <- as.numeric(X %*% object$coefficients[colnames(X)])`, retornant log-odds (`"link"`), probabilitats (`"response"`) o classes binàries (`"class"`) sense cap estructura `if`/`else` sobre predictors.
4. **`simulate_disease(model, newdata)`** crida `predict(model, newdata, type = "response")` i genera el vector binari d'asma amb `rbinom()`.
5. **`combine_cohort()` i `generate_disease()`** alineen les taules de genètica, ambient i clínica per `id` (encara que tinguin les files permutades), calibren el model si no es passa preconstruït i retornen `data.frame(id, asthma)` amb el model i el resum de calibratge adjunts com a atributs.

## Integració amb els altres mòduls i generació del conjunt sintètic

Des de l'arrel del projecte, en una sessió de R base (sense paquets externs):

```r
source("R/genetics.R")
source("R/environment.R")
source("R/clinical.R")
source("R/disease.R")

set.seed(42)
n <- 10000L
genetics <- generate_genetics(n)
genetics$id <- seq_len(n)
environment <- generate_environment(n, id = genetics$id)
clinical <- generate_clinical(genetics, environment)
disease <- generate_disease(genetics, environment, clinical)

model <- attr(disease, "model")
attr(disease, "calibration")

# Predicció directa sobre nous pacients amb predict()
nous_pacients <- data.frame(
  rs7216389_T_dosage = c(0L, 2L),
  hrv_wheeze = c(0L, 1L),
  atopy = c(0L, 1L),
  smoke = c(0L, 1L),
  preterm = c(0L, 1L)
)
predict(model, newdata = nous_pacients, type = "response")
predict(model, newdata = nous_pacients, type = "class")
```

Per generar i exportar automàticament la cohort sintètica completa (`10.000` individus × `44` columnes) i la versió anonimitzada de marcadors per compartir amb la classe (`data/synthetic/childhood_asthma_dataset.csv` i `data/synthetic/childhood_asthma_release.csv`, mantenint `INTERNAL_marker_key.csv` en privat):

```sh
Rscript --vanilla R/generate_dataset.R
```

Les probabilitats latents $p_i$ no s'exporten mai als fitxers CSV públics per preservar la integritat del repte de descobriment.

## Validació experimental i comparació amb el baseline

```sh
Rscript --vanilla validation/validate_disease.R
```

També es pot executar des de RStudio carregant `source("validation/validate_disease.R")` i executant `run_disease_validation()`. [Script de validació](../../validation/validate_disease.R)

**Hipòtesi experimental avaluada:** ambdós models (model principal amb interacció `17q21 × HRV-wheezing` i *baseline* purament additiu) calibraran la prevalença global al 9 % i permetran recuperar les OR principals mitjançant regressió logística, però només el model amb interacció reproduirà l'amplificació estratificada del risc genètic de `rs7216389` en infants amb `hrv_wheeze = 1` respecte de `hrv_wheeze = 0`, sense generar senyals falsos en els 30 SNPs neutres.

S'han verificat prèviament tots els contractes del codi: exactitud numèrica de `predict()` respecte del càlcul manual ($< 10^{-12}$) per a `link`, `response`, `class`, files individuals i taules buides; determinisme exacte (`identical()`) en repetir la llavor; invariància davant permutacions de files per `id`; i error de calibratge de la prevalença esperada inferior a $10^{-9}$.

### Comparació principal ($N = 10.000$, llavor 42)

| Mètrica | Objectiu o paràmetre | Model amb interacció | Baseline additiu |
|---|---:|---:|---:|
| Intercept calibrat ($\beta_0$) | — | −3,360 | −3,071 |
| Prevalença esperada d'asma | 9,00 % | 9,00 % | 9,00 % |
| Prevalença observada d'asma | 9,00 % | 9,22 % | 9,68 % |
| OR `rs7216389_T_dosage` | 1,40 | 1,364 | 1,455 |
| OR `hrv_wheeze` | 2,00 | 2,086 | 1,991 |
| OR `atopy` | 1,70 | 1,620 | 1,771 |
| OR `smoke` | 1,24 | 1,279 | 1,245 |
| OR `preterm` | 1,40 | 1,446 | 1,396 |
| OR interacció `17q21 × HRV` | 1,80 / 1,00 | **1,604** ($p = 1{,}35 \times 10^{-5}$) | 0,866 ($p = 0{,}183$) |
| OR estratificada de 17q21 amb `hrv_wheeze = 0` | 1,40 | 1,369 | 1,457 |
| OR estratificada de 17q21 amb `hrv_wheeze = 1` | 2,52 / 1,40 | **2,182** | 1,258 |

[Comparació resumida](../../results/disease/model_comparison.csv) · [Recuperació de paràmetres](../../results/disease/parameter_recovery.csv)

### Recuperació de paràmetres i risc estratificat ($N = 10.000$, llavor 42)

En ajustar `glm(asthma ~ rs7216389_T_dosage * hrv_wheeze + atopy + smoke + preterm, family = binomial())` sobre les dades simulades pel model principal, tots sis paràmetres programats queden dins del seu interval de confiança del 95 %:

| Terme | OR programada | OR recuperada (GLM) | IC 95 % | Valor $p$ |
|---|---:|---:|---|---:|
| `rs7216389_T_dosage` | 1,40 | 1,364 | 1,197 – 1,554 | $3{,}13 \times 10^{-6}$ |
| `hrv_wheeze` | 2,00 | 2,086 | 1,545 – 2,817 | $1{,}58 \times 10^{-6}$ |
| `atopy` | 1,70 | 1,620 | 1,395 – 1,881 | $2{,}73 \times 10^{-10}$ |
| `smoke` | 1,24 | 1,279 | 1,063 – 1,538 | $9{,}07 \times 10^{-3}$ |
| `preterm` | 1,40 | 1,446 | 1,145 – 1,827 | $1{,}98 \times 10^{-3}$ |
| `rs7216389_T_dosage:hrv_wheeze` | 1,80 | 1,604 | 1,297 – 1,985 | $1{,}35 \times 10^{-5}$ |

La distribució estratificada del risc pels sis perfils de `rs7216389 × hrv_wheeze` mostra clarament la diferència entre ambdós models:

| Genotip `rs7216389` | `hrv_wheeze` | $n$ | Prev. predita (int.) | Prev. observada (int.) | Prev. observada (additiu) |
|---|---|---:|---:|---:|---:|
| `CC` (0) | 0 | 2.294 | 4,12 % | 4,66 % | 5,84 % |
| `CT` (1) | 0 | 3.972 | 5,61 % | 5,97 % | 8,38 % |
| `TT` (2) | 0 | 1.749 | 7,57 % | 8,12 % | 11,32 % |
| `CC` (0) | 1 | 370 | 8,65 % | 10,27 % | 12,70 % |
| `CT` (1) | 1 | 994 | 18,90 % | 18,61 % | 14,29 % |
| `TT` (2) | 1 | 621 | **37,11 %** | **34,30 %** | 18,36 % |

[Taula de risc estratificat](../../results/disease/stratified_risk.csv) · [Figura de validació](../../results/disease/disease_validation.png)

### Control de marcadors neutres i estructura genètica (GWAS marginal)

En executar una regressió logística univariant `asthma ~ marker` sobre tots 36 SNPs del conjunt principal ($N = 10.000$, llavor 42), el marcador causal `rs7216389_T_dosage` obté el senyal més fort (OR marginal 1,778; $p = 3{,}88 \times 10^{-30}$; $p_{\text{Bonf}} = 1{,}40 \times 10^{-28}$), seguit immediatament pels quatre tags en LD de 17q21 (`rs2290400`, `rs9303277`, `rs12936231`, `rs11557467`; tots amb $p \le 2{,}12 \times 10^{-23}$).

Entre els **30 SNPs neutres**, només 1 presenta $p < 0{,}05$ sense correcció (`snp_015`, $p = 0{,}0455$, coherent amb els 1,5 esperats per atzar) i **0 sobreviuen l'ajust de Bonferroni** ($p_{\text{Bonf}} = 1{,}000$). Per a `rs6967330_A_dosage` (*CDHR3*), l'associació marginal directa sobre l'asma general és gairebé nul·la (OR 1,009; $p = 0{,}878$), d'acord amb el seu paper exclusivament mediat a través de `rvc` (`glm(rvc ~ rs6967330_A_dosage)` recupera OR $\approx 1{,}51$ a `clinical_and_environment.md`). [Resultats del cribratge GWAS](../../results/disease/gwas_check.csv)

### Sensibilitat a la llavor i a la mida mostral

S'han executat **120 rèpliques** (20 llavors × 3 mides de cohort × 2 models). Cada fila mostra la mitjana de les 20 rèpliques; el MAE de prevalença s'expressa en punts percentuals respecte del 9 % objectiu:

| Model | $N$ | MAE prev. (pp) | OR 17q21 | OR HRV | OR atòpia | OR fum | OR preterme | OR int. | Potència int. ($p<0{,}05$) | OR 17q21 ($W=0$) | OR 17q21 ($W=1$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Interacció | 2.000 | 0,523 | 1,505 | 2,408 | 1,684 | 1,263 | 1,445 | 1,687 | 60 % | 1,505 | 2,516 |
| Additiu | 2.000 | 0,558 | 1,456 | 2,313 | 1,652 | 1,278 | 1,458 | 0,940 | 5 % | 1,457 | 1,369 |
| Interacció | 10.000 | 0,272 | 1,394 | 2,023 | 1,696 | 1,258 | 1,400 | 1,819 | **100 %** | 1,395 | 2,519 |
| Additiu | 10.000 | 0,250 | 1,414 | 2,002 | 1,717 | 1,267 | 1,414 | 1,012 | 15 % | 1,415 | 1,424 |
| Interacció | 50.000 | 0,088 | 1,402 | 2,005 | 1,701 | 1,233 | 1,398 | 1,794 | **100 %** | 1,402 | 2,511 |
| Additiu | 50.000 | 0,065 | 1,397 | 2,021 | 1,714 | 1,241 | 1,391 | 0,995 | 5 % | 1,397 | 1,388 |

A mesura que augmenta $N$, l'error de prevalença convergeix cap a zero en tots dos models i totes sis OR estimades convergeixen cap als valors programats (`1,40`, `2,00`, `1,70`, `1,24`, `1,40` i `1,80`). A $N = 10.000$ —la mida escollida per al conjunt compartit amb la classe—, la potència per detectar la interacció `17q21 × HRV` assoleix el **100 %** en el model principal, mentre que en el *baseline* additiu la taxa de falsos positius roman prop del nivell nominal del 5 %. [Resultats complets de sensibilitat](../../results/disease/seed_sensitivity.csv)

### Comparació externa amb cohorts i abast

La comparació amb estudis reals requereix distingir entre efectes condicionals i marginals. En incloure la mediació `17q21 → HRV-wheezing` (a `R/clinical.R`) juntament amb la interacció `17q21 × HRV` (a `R/disease.R`), l'OR marginal no ajustada de `rs7216389` sobre l'asma se situa al voltant d'1,8–1,9 (lleugerament per sobre de l'1,41 de la metaanàlisi pediàtrica general) i l'OR marginal de `hrv_wheeze` al voltant de 4,4–4,8 (proper a l'OR 5,2 de COAST). En canvi, l'efecte condicional en absència de sibilàncies (`1,40`) i el perfil estratificat reflecteixen directament el patró descrit per Çalışkan et al. sense arribar a l'extrem de l'OR = 26,1 d'una cohort petita d'alt risc.

Com a limitacions principals d'abast, el model resumeix la història clínica precoç en variables binàries sense estructura longitudinal ni severitat d'exacerbacions, fa servir aproximacions d'RR a OR per a `hrv_wheeze` i un efecte directe conservador calibrat per a `atopy`, i manté els efectes de *CDHR3* restringits a la via mediada per `rvc`. Tots els paràmetres romanen centralitzats a `config/disease.csv` per facilitar futurs anàlisis de sensibilitat o ampliacions del fenotip.
