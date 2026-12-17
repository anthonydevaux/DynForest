# How to use \`DynForest\` with survival outcome?

## Illustrative dataset: `pbc2` dataset

The `pbc2` dataset (Murtaugh et al. 1994) is loaded with the package
`DynForest` to illustrate its function abilities. `pbc2` data come from
a clinical trial conducted by the Mayo Clinic between 1974 and 1984 to
treat the primary biliary cholangitis (PBC), a chronic liver disease.
312 patients were enrolled in a clinical trial to evaluate the
effectiveness of D-penicillamine compared to a placebo to treat the PBC
and were followed since the clinical trial ends, leading to a total of
1945 observations. During the follow-up, several clinical continuous
markers were collected over time such as: the level of serum bilirubin
(`serBilir`), the level of serum cholesterol (`serChol`), the level of
albumin (`albumin`), the level of alkaline (`alkaline`), the level of
aspartate aminotransferase (`SGOT`), platelets count (`platelets`) and
the prothrombin time (`prothrombin`). 4 non-continuous time-dependent
predictors were also collected: the presence of ascites (`ascites`), the
presence of hepatomegaly (`hepatomegaly`), the presence of blood vessel
malformations in the skin (`spiders`) and the edema levels (`edema`).
These time-dependent predictors were recorded according to `time`
variable. In addition to these time-dependent predictors, few predictors
were collected at enrollment: the sex (`sex`), the age (`age`) and the
drug treatment (`drug`). During the follow-up, 140 patients died before
transplantation, 29 patients were transplanted and 143 patients were
censored alive (`event`). The time of first event (censored alive or any
event) was considered as the event time (`years`)

``` r

library("DynForest")
data(pbc2)
head(pbc2)
#>    id      time ascites hepatomegaly spiders                   edema serBilir
#> 1   1 0.0000000     Yes          Yes     Yes edema despite diuretics     14.5
#> 2   1 0.5256817     Yes          Yes     Yes edema despite diuretics     21.3
#> 3  10 0.0000000     Yes           No     Yes edema despite diuretics     12.6
#> 4 100 0.0000000      No          Yes      No                No edema      2.3
#> 5 100 0.4681853      No          Yes      No                No edema      2.5
#> 6 100 0.9801774     Yes           No      No      edema no diuretics      2.9
#>   serChol albumin alkaline  SGOT platelets prothrombin histologic      drug
#> 1     261    2.60     1718 138.0       190        12.2          4 D-penicil
#> 2      NA    2.94     1612   6.2       183        11.2          4 D-penicil
#> 3     200    2.74      918 147.3       302        11.5          4   placebo
#> 4     178    3.00      746 178.3       119        12.0          4   placebo
#> 5      NA    2.94      836 189.1        98        11.4          4   placebo
#> 6      NA    3.02      650 124.0        99        11.7          4   placebo
#>        age    sex     years event
#> 1 58.76684 female 1.0951703     2
#> 2 58.76684 female 1.0951703     2
#> 3 70.56182 female 0.1396342     2
#> 4 51.47027   male 1.5113350     2
#> 5 51.47027   male 1.5113350     2
#> 6 51.47027   male 1.5113350     2
```

For the illustration, 4 time-dependent predictors (`serBilir`, `SGOT`,
`albumin` and `alkaline`) and 3 predictors measured at enrollment
(`sex`, `age` and `drug`) were considered. We aim to predict the death
without transplantation on patients suffering from primary biliary
cholangitis (PBC) using clinical and socio-demographic predictors,
considering the transplantation as a competing event.

## Data management

To begin, we split the subjects into two datasets: (i) one dataset to
train the random forest using $`2/3`$ of patients; (ii) one dataset to
predict on the other $`1/3`$ of patients. The random seed is set to 1234
for replication purpose.

``` r

set.seed(1234)
id <- unique(pbc2$id)
id_sample <- sample(id, length(id)*2/3)
id_row <- which(pbc2$id %in% id_sample)
pbc2_train <- pbc2[id_row,]
pbc2_pred <- pbc2[-id_row,]
```

Then, we build the dataframe `timeData_train` in the longitudinal format
(i.e., one observation per row) for the longitudinal predictors
including: `id` the unique patient identifier; `time` the observed time
measurements; `serBilir`, `SGOT`, `albumin` and `alkaline` the
longitudinal predictors. We also build the dataframe `fixedData_train`
with the time-fixed predictors including: `id` the unique patient
identifier; `age`, `drug` and `sex` predictors measured at enrollment.
The nature of each predictor needs to be properly defined with
[`as.factor()`](https://rdrr.io/r/base/factor.html) function for
categorical predictors (e.g., `drug` and `sex`).

``` r

timeData_train <- pbc2_train[,c("id","time",
                                "serBilir","SGOT",
                                "albumin","alkaline")]
fixedData_train <- unique(pbc2_train[,c("id","age","drug","sex")])
```

## Specification of the models for the time-dependent predictors

The first step of the random forest building consists in specify the
mixed model of each longitudinal predictor through a list containing the
fixed and random formula for the fixed effect and random effects of the
mixed models, respectively. Here, we assume a linear trajectory for
`serBilir`, `albumin` and `alkaline`, and quadratic trajectory for
`SGOT.` Although, we restricted this example to linear and quadratic
functions of time, we note that any function can be considered including
splines.

``` r

timeVarModel <- list(serBilir = list(fixed = serBilir ~ time,
                                     random = ~ time),
                     SGOT = list(fixed = SGOT ~ time + I(time^2),
                                 random = ~ time + I(time^2)),
                     albumin = list(fixed = albumin ~ time,
                                    random = ~ time),
                     alkaline = list(fixed = alkaline ~ time,
                                     random = ~ time))
```

For this illustration, the outcome object contains a list with `type`
set to `surv` (for survival data) and `Y` contain’s a dataframe in wide
format (one subject per row) with: `id` the unique patient identifier;
`years` the time-to-event data; `event` the event indicator.

``` r

Y <- list(type = "surv",
          Y = unique(pbc2_train[,c("id","years","event")]))
```

## Random forest building

We build the random forest using
[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md)
function with the following code:

``` r

res_dyn <- dynforest(timeData = timeData_train, 
                     fixedData = fixedData_train,
                     timeVar = "time", idVar = "id", 
                     timeVarModel = timeVarModel, Y = Y,
                     ntree = 200, mtry = 3, nodesize = 2, minsplit = 3,
                     cause = 2, seed = 1234)
```

In a survival context with multiple events, it is necessary to specify
the event of interest with the argument `cause.` We thus fixed `cause` =
2 to specify the event of interest (i.e., the death event). For the
hyperparameters, we arbitrarily chose `mtry` = 3, `nodesize` = 2 and
`minsplit` = 3 and we will discuss this point in section 4.8.

Overall information about the random forest can be output with the
[`summary()`](https://rdrr.io/r/base/summary.html) function as displayed
below for our example:

``` r
summary(res_dyn)

dynforest executed for survival (competing risk) outcome 
    Splitting rule: Fine & Gray statistic test 
    Out-of-bag error type: Integrated Brier Score 
    Leaf statistic: Cumulative incidence function 
---------------- 
Input 
    Number of subjects: 208 
    Longitudinal: 4 predictor(s) 
    Numeric: 1 predictor(s) 
    Factor: 2 predictor(s) 
---------------- 
Tuning parameters 
    mtry: 3 
    nodesize: 2 
    minsplit: 3 
    ntree: 200 
---------------- 
---------------- 
dynforest summary 
    Average depth per tree: 6.61
    Average number of leaves per tree: 27.91
    Average number of subjects per leaf: 4.76
    Average number of events of interest per leaf: 1.94
----------------
Computation time
    Number of cores used: 15
    Time difference of 2.153537 mins
---------------- 
```

We executed
[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md)
function for a survival outcome with competing events. In this mode, we
use the Fine & Gray statistic test as the splitting rule and the
cumulative incidence function (CIF) as the leaf statistic. To build the
random forest, we included 208 subjects with 4 longitudinal
(`Longitudinal`), 1 continuous (`Numeric`) and 2 categorical (`Factor`)
predictors. The [`summary()`](https://rdrr.io/r/base/summary.html)
function returns some statistics about the trees. For instance, we have
on average 4.8 subjects and 1.9 death events per leaf. The number of
subjects per leaf should always be higher than `nodesize`
hyperparameter. OOB error should be first computed using
[`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md)
function (see section 4.5) to be displayed on summary output.

To further investigate the tree structure, the split details can be
output using
[`get_tree()`](https://anthonydevaux.github.io/DynForest/reference/get_tree.md)
function with the following code (for tree 1):

``` r
head(get_tree(dynforest_obj = res_dyn, tree = 1))

          type id_node var_split feature    threshold   N Nevent depth
1 Longitudinal       1         3       1  -0.19327319 133     54     1
2 Longitudinal       2         2       1  28.39373114  27     22     2
3 Longitudinal       3         2       2  -0.05419481 106     32     2
4 Longitudinal       4         4       2  11.88059328  21     16     3
5 Longitudinal       5         4       1 364.77045464   6      6     3
6 Longitudinal       6         1       2   0.15580774  64     10     3
```

``` r
tail(get_tree(dynforest_obj = res_dyn, tree = 1))

           type id_node var_split feature threshold N Nevent depth
52         Leaf     226        NA      NA        NA 2      2     8
53         Leaf     227        NA      NA        NA 2      2     8
54         Leaf     448        NA      NA        NA 8      1     9
55 Longitudinal     449         4       2 0.1631562 6      4     9
56         Leaf     898        NA      NA        NA 4      2    10
57         Leaf     899        NA      NA        NA 2      2    10
```

Looking at the head of
[`get_tree()`](https://anthonydevaux.github.io/DynForest/reference/get_tree.md)
function output, we see that subjects were split at node 1 (`id_node`)
using the first random-effect (`feature` = 1) of the third
`Longitudinal` predictor (`var_split` = 3) with `threshold` = -0.1933.
`var_split` = 3 corresponds to `albumin`, so subjects at node 1 with
`albumin` values below to -0.1933 are assigned in node 2, otherwise in
node 3. The last rows of random forest given by the tail of
[`get_tree()`](https://anthonydevaux.github.io/DynForest/reference/get_tree.md)
function output provide the leaves descriptions. For instance, row 56, 4
subjects are included in leaf 898, and 2 subjects have the event of
interest.

Estimated cumulative incidence function (CIF) which in each leaf of a
tree can be displayed using
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) function. For
instance, the CIF of the cause of interest for leaf 898 in the tree 1
can be displayed using the following code:

``` r

plot(res_dyn, tree = 1, nodes = 898)
```

![Figure 1: Estimated cumulative incidence functions in tree 1 and node
898.](Figures/DynForestR_surv_CIF.png)

Figure 1: Estimated cumulative incidence functions in tree 1 and node
898.

CIF of a single tree is not meant to be interpreted alone. The CIF
should be average over all trees of the random forest. For a subject,
estimated CIF over the random forest is obtained by averaging all the
tree-specific CIF of the tree-leaf where the subject belongs. This can
be done with the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) function such
as:

``` r

plot(res_dyn, id = 104, max_tree = 9)
```

![Figure 2: Estimated cumulative incidence functions for subject 104
over 9 trees.](Figures/DynForestR_surv_CIF9.png)

Figure 2: Estimated cumulative incidence functions for subject 104 over
9 trees.

In this example, we display in Figure 2 for subject 104 the
tree-specific CIF for the 9 first trees where this subject is used to
grow the trees. This figure shows how the estimated CIF can be differ
across the trees and requires to be averaged as each is calculated from
information of the few subjects belonging to a leaf.

## Out-Of-Bag error

The Out-Of-Bag error (OOB) aims at assessing the prediction abilities of
the random forest. With a survival outcome, the OOB error is evaluated
using the Integrated Brier Score (IBS) (Gerds and Schumacher 2006). It
is computed using
[`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md)
function with an object of class `dynforest` as main argument, such as:

``` r

res_dyn_OOB <- compute_ooberror(dynforest_obj = res_dyn)
```

[`compute_ooberror()`](https://anthonydevaux.github.io/DynForest/reference/compute_ooberror.md)
returns the OOB errors by individual. The overall OOB error for the
random forest is obtained by averaging the individual specific OOB
error, and can be displayed using
[`print()`](https://rdrr.io/r/base/print.html) or directly by calling
the object.

``` r
res_dyn_OOB

[1] 0.1247302
```

We obtain an IBS of 0.125 computed from time 0 to the maximum event
time. The time range can be modified using `IBS.min` and `IBS.max`
arguments to define the minimum and maximum, respectively. To maximize
the prediction ability of the random forest, the hyperparameters can be
tuned, that is chosen as those that minimize the OOB error (see section
4.8).

## Individual prediction of the outcome

The [`predict()`](https://rdrr.io/r/stats/predict.html) function allows
to predict the outcome for a new subject using the trained random
forest. The function requires the individual data: time-dependent
predictors in `timeData` and time-fixed predictors in `fixedData.` For a
survival outcome, dynamic predictions can be computed by fixing a
prediction time (called landmark time, argument `t0`) from which
prediction is made. In this case, only the history of the individual up
to this landmark time (including the longitudinal and time-fixed
predictors) will be used. In particular, if landmark time is fixed to 0,
only the information at time 0 will be considered for predicting the
outcome.

For the illustration, we only select the subjects still at risk at the
landmark time of 4 years. We build the dataframe for those subjects and
we predict the individual-specific CIF using
[`predict()`](https://rdrr.io/r/stats/predict.html) function as follows:

``` r

id_pred <- unique(pbc2_pred$id[which(pbc2_pred$years>4)])
pbc2_pred_tLM <- pbc2_pred[which(pbc2_pred$id %in% id_pred),]
timeData_pred <- pbc2_pred_tLM[,c("id","time",
                                  "serBilir","SGOT",
                                  "albumin","alkaline")]
fixedData_pred <- unique(pbc2_pred_tLM[,c("id","age","drug","sex")])
pred_dyn <- predict(object = res_dyn, 
                    timeData = timeData_pred, 
                    fixedData = fixedData_pred,
                    idVar = "id", timeVar = "time",
                    t0 = 4)
```

The [`predict()`](https://rdrr.io/r/stats/predict.html) function
provides several elements as described in section 3.2. In addition, the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) function can be
used to display the CIF of the outcome (here death before
transplantation) for subjects indicated with argument `id`. For
instance, we compute the CIF for subjects 102 and 260 with the following
code and display them in Figure 3.

``` r

plot(pred_dyn, id = c(102, 260))
```

![Figure 3: Predicted cumulative incidence function for subjects 102 and
260 from landmark time of 4 years (represented by the dashed vertical
line)](Figures/DynForestR_surv_predCIF.png)

Figure 3: Predicted cumulative incidence function for subjects 102 and
260 from landmark time of 4 years (represented by the dashed vertical
line)

The first year after the landmark time (at 4 years), we observe a rapid
increase of the risk of death for subject 260 compared to subject 102.
We also notice that after 10 years from landmark time, subject 260 has a
probability of death about 2.5 times higher than the one of subject 102.

## Predictiveness of the variables

### Variable importance

The main objective of the random forest is to predict an outcome. But
usually, we are interested in identifying which predictors are the most
predictive. The VIMP statistic (Ishwaran et al. 2008) can be computed
using
[`compute_vimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_vimp.md)
function. This function returns the VIMP statistic for each predictor
with `$Importance` element. These results can also be displayed using
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) function,
either in absolute value by default or in percentage with `PCT` argument
set to `TRUE`.

``` r

res_dyn_VIMP <- compute_vimp(dynforest_obj = res_dyn, seed = 123)
```

``` r

p1 <- plot(res_dyn_VIMP, PCT = TRUE)
```

The VIMP results are displayed in Figure 4A. The most predictive
variables are `serBilir`, `albumin` and `age` with the largest VIMP
percentage. By removing the association between `serBilir` and the
event, the OOB error was increased by 27%.

In the case of correlated predictors, the predictors can be regrouped
into dimensions and the VIMP can be computed at the dimension group
level with the gVIMP statistic. Permutation is done for each variable of
the group simultaneously. The gVIMP is computed with the
[`compute_gvimp()`](https://anthonydevaux.github.io/DynForest/reference/compute_gvimp.md)
function in which the `group` argument defines the group of predictors
as a list. For instance, with two groups of predictors (named group1 and
group2), the gVIMP statistic is computed using the following code:

``` r

group <- list(group1 = c("serBilir","SGOT"),
              group2 = c("albumin","alkaline"))
res_dyn_gVIMP <- compute_gvimp(dynforest_obj = res_dyn,
                               group = group, seed = 123)
```

``` r

p2 <- plot(res_dyn_gVIMP, PCT = TRUE)
```

Similar to VIMP statistic, the gVIMP results can be displayed using
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) function. The
Figure 4B shows that group1 has the highest gVIMP percentage with 33%.

``` r

plot_grid(p1, p2, labels = c("A", "B"))
```

![Figure 4: (A) VIMP statistic and (B) grouped-VIMP statistic displayed
as a percentage of loss in OOB error of prediction. group1 includes
serBilir and SGOT; group2 includes albumin and
alkaline.](Figures/DynForestR_surv_VIMP_gVIMP.png)

Figure 4: (A) VIMP statistic and (B) grouped-VIMP statistic displayed as
a percentage of loss in OOB error of prediction. group1 includes
serBilir and SGOT; group2 includes albumin and alkaline.

To compute the gVIMP statistic, the groups can be defined regardless of
the number of predictors. However, the comparison between the groups may
be harder when group sizes are very different.

### Minimal depth

To go further into the understanding of the tree building process, the
[`compute_vardepth()`](https://anthonydevaux.github.io/DynForest/reference/compute_vardepth.md)
function extracts information about the average minimal depth by feature
(`$min_depth`), the minimal depth for each feature and each tree
(`$var_node_depth`), the number of times that the feature is used for
splitting for each feature and each tree (`$var_count`).

Using an object from
[`compute_vardepth()`](https://anthonydevaux.github.io/DynForest/reference/compute_vardepth.md)
function, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
function allows to plot the distribution of the average minimal depth
across the trees. `plot_level` argument defines how the average minimal
depth is plotted, by predictor or feature.

The distribution of the minimal depth level is displayed in Figure 5 by
predictor and feature. Note that the minimal depth level should always
be interpreted with the number of trees where the predictor/feature is
found. Indeed, to accurately appreciate the importance of a variable
minimal depth, the variable has to be systematically part of the
candidates at each node. This is why we strongly advice to compute the
minimal depth on random forest with `mtry` hyperparameter chosen at its
maximum (as done below).

``` r

res_dyn_max <- dynforest(timeData = timeData_train, 
                         fixedData = fixedData_train,
                         timeVar = "time", idVar = "id", 
                         timeVarModel = timeVarModel, Y = Y,
                         ntree = 200, mtry = 7, nodesize = 2, minsplit = 3, 
                         cause = 2, seed = 1234)
```

``` r

depth_dyn <- compute_vardepth(dynforest_obj = res_dyn_max)
p1 <- plot(depth_dyn, plot_level = "predictor")
p2 <- plot(depth_dyn, plot_level = "feature")
```

``` r

plot_grid(p1, p2, labels = c("A", "B"))
```

![Figure 5: Average minimal depth level by predictor (A) and feature
(B).](Figures/DynForestR_surv_mindepth.png)

Figure 5: Average minimal depth level by predictor (A) and feature (B).

In our example, we ran a random forest with mtry hyperparameter set to
its maximum (i.e., `mtry` = 7) and we computed the minimal depth on this
random forest. We observe that `serBilir`, `albumin` and `age` have the
lowest minimal depth, indicating these predictors are used to split the
subjects at early stages in all the 200 trees (Figure 5A). The minimal
depth level by feature (Figure 5B) provides more advanced details about
the tree building process. For instance, we can see that the
random-effects of `serBilir` (indicating by bi0 and bi1 in the graph)
are the earliest features used on 200 and 185 out of 200 trees,
respectively.

## Guidelines to tune the hyperparameters

The predictive performance of the random forest strongly depends on the
hyperparameters `mtry`, `nodesize` and `minsplit.` They should therefore
be chosen thoroughly. `nodesize` and `minsplit` hyperparameters control
the tree depth. The trees need to be deep enough to ensure that the
predictions are accurate. By default, we fixed `nodesize` and `minsplit`
at the minimum, that is `nodesize` = 1 and `minsplit` = 2. However, with
a large number of individuals, the tree depth could be slightly
decreased by increasing these hyperparameters in order to reduce the
computation time.

`mtry` hyperparameter defines the number of predictors randomly drawn at
each node. By default, we chose `mtry` equal to the square root of the
number of predictors as usually recommended (Bernard et al. 2009).
However, this hyperparameter should be carefully tuned with possible
values between 1 and the number of predictors. Indeed, the predictive
performance of the random forest is highly related to this
hyperparameter.

In the illustration, we tuned `mtry` for every possible values (1 to 7).
Figure 6 displays the OOB error according to `mtry` hyperparameter.

![Figure 6: OOB error according to mtry
hyperparameter](Figures/DynForestR_surv_mtrytuned.png)

Figure 6: OOB error according to mtry hyperparameter

We can see on this figure large OOB error difference according to `mtry`
hyperparameter. In particular, we observe the worst predictive
performance for `mtry` = 1. The minimum OOB error value is obtained for
`mtry` = 6 although differences from `mtry` = 3 to `mtry` = 7 seem
relatively minimal. Moreover, larger `mtry` value have a significant
impact on the computation time. Using all available cores but one
(default `ncores = NULL`, here 15 cores),
[`dynforest()`](https://anthonydevaux.github.io/DynForest/reference/dynforest.md)
function has been executed in 1.1, 1.7, 2.2, 2.5, 3.0, 3.5 and 3.8
minutes, for `mtry` values ranging from 1 to 7, respectively
(computation times depend on the machine and on the number of cores).
The number of subjects, time measurements, trees and their depths may
also contribute to larger computation time. This graph reflects how
crucial it is to carefully tune this hyperparameter.

## References

Bernard, Simon, Laurent Heutte, and Sébastien Adam. 2009. “Influence of
Hyperparameters on Random Forest Accuracy.” *International Workshop on
Multiple Classifier Systems*, 171–80.
https://doi.org/<https://doi.org/10.1007/978-3-642-02326-2_18>.

Gerds, Thomas A., and Martin Schumacher. 2006. “Consistent Estimation of
the Expected Brier Score in General Survival Models with Right-Censored
Event Times.” *Biometrical Journal* 48 (6): 1029–40.
<https://doi.org/10.1002/bimj.200610301>.

Ishwaran, Hemant, Udaya B. Kogalur, Eugene H. Blackstone, and Michael S.
Lauer. 2008. “Random Survival Forests.” *The Annals of Applied
Statistics* 2 (3): 841–60. <https://doi.org/10.1214/08-AOAS169>.

Murtaugh, Paul A., E. Rolland Dickson, Gooitzen M. Van Dam, et al. 1994.
“Primary Biliary Cirrhosis: Prediction of Short-Term Survival Based on
Repeated Patient Visits.” *Hepatology* 20 (1): 126–34.
<https://doi.org/10.1002/hep.1840200120>.
