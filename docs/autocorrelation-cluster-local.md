# Local statistics for spatial autocorrelation and clusters

## Background

Spatial dependence means that the value of a variable at a specific location is determined (in part) by the values of the same or other variables at neighboring locations, due to the existence of a (statistical and causal) relationship. Spatial dependence is measured by statistical indicators of spatial autocorrelation[<a href="#ref-1">1</a>]. In the context of epidemic spreads, the mathematical determination of spatial dependence is primarily used to investigate clusters and hotspots of a specific infectious disease (e.g., in terms of [incidence](infections-indicators.md#incidence), deaths per capita, or [excess mortality](https://en.wikipedia.org/wiki/Excess_mortality)). Communicable diseases often exhibit spatial dependence: since spatial interactions between subregions of a larger area decrease as distance increases ([distance decay](https://en.wikipedia.org/wiki/Distance_decay)), clusters with high or relatively low case densities frequently emerge. Commuter flows play a significant role in the transmission of many infectious diseases. Furthermore, clusters also arise from individual super-spreading events[<a href="#ref-2">2</a>][<a href="#ref-3">3</a>][<a href="#ref-4">4</a>][<a href="#ref-5">5</a>][<a href="#ref-6">6</a>]. 

## Spatial autocorrelation

Spatial autocorrelation refers to the degree to which observations of a variable at nearby geographical locations are statistically related to each other, i.e., it is the correlation with the values ​​of neighboring or nearby regions. It describes the spatial pattern of a variable, indicating whether similar values tend to cluster together (positive spatial autocorrelation), dissimilar values are located near each other (negative spatial autocorrelation), or spatial patterns occur purely randomly (no spatial autocorrelation). Spatial autocorrelation is an important concept in [spatial analysis](https://en.wikipedia.org/wiki/Spatial_analysis), which is typically used to identifying underlying geographical patterns and dependencies in the data[<a href="#ref-1">1</a>]. For the analysis of spatial autocorrelation or the detection of clusters there are both global and local approaches[<a href="#ref-1">1</a>][<a href="#ref-2">2</a>].


## Local statistics

The latter approaches calculate indicators for any spatial object. These are typically called *LISA (Local Indicators of Spatial Association)*[<a href="#ref-7">7</a>][<a href="#ref-8">8</a>][<a href="#ref-9">9</a>]:

### Local Getis-Ord Gi Statistic $$G_i^*$$

Getis-Ord $$G_i^*$$ identifies local spatial clusters of high or low values by detecting statistically significant hotspots and cold spots at specific locations within a study area:

$$G_i^* = \frac{\sum_j w_{ij} x_j}{\sum_j x_j}$$

where $$G_i^*$$ is the local $$G$$ statistic for spatial unit $$i$$, $$w_{ij}$$ is the [spatial weight between spatial units $$i$$ and $$j$$](neighborhood-matrix.md#spatial-weights-matrix), and $$x_j$$ is the observed attribute value for spatial unit $$j$$. The statistic measures the local spatial concentration of high or low values around a specific spatial unit $$i$$, *including the unit $$i$$ itself*.

The expected value under the null hypothesis (= there is no clustering surrounding region $$i$$) equals:

$$E(G_i^*) = \frac{\sum_j w_{ij}}{n}$$

where $$n$$ is the total number of spatial units and $$w_{ij}$$ represents the spatial weights.

The variance of $$G_i^*$$ is calculated as follows:

$$Var(G_i^*) = E[(G_i^*)^2] - [E(G_i^*)]^2$$

where $$E[(G_i^*)^2]$$ is the expected squared value of the local Getis-Ord Gi* statistic under the null hypothesis of spatial randomness.

For the significance test, the value of $$G_i^*$$ is converted into the following test statistic:

$$Z(G_i^*) = \frac{G_i^* - E(G_i^*)}{\sqrt{Var(G_i^*)}}$$

where $$G_i^*$$ is the observed local Getis-Ord statistic, $$E(G_i^*)$$ is its expected value under the null hypothesis, and $$Var(G_i^*)$$ is its variance. The resulting $$Z$$ score indicates whether high or low values are significantly spatially clustered around location $$i$$. A significantly positive $$Z$$ score indicates a *hotspot*, whereas a significantly negative $$Z$$ score indicates a *cold spot*.

### Local Moran's I statistic

Local Moran's I identifies local spatial clusters and spatial outliers by measuring the degree of spatial autocorrelation around each spatial unit within a given study area. It determines whether a spatial unit with a high or low attribute value is surrounded by spatial units with similar or dissimilar values, respectively:

$$I_i = \frac{(x_i - \bar{x})}{S^2} \sum_j w_{ij}(x_j - \bar{x})$$

where $$I_i$$ is the local Moran's I statistic for spatial unit $$i$$, $$x_i$$ and $$x_j$$ are the observed attribute values for spatial units $$i$$ and $$j$$, respectively, $$\bar{x}$$ is the mean of all observed values, $$w_{ij}$$ is the [spatial weight between spatial units $$i$$ and $$j$$](neighborhood-matrix.md#spatial-weights-matrix), and $$S^2$$ is the variance of the observed values, commonly defined as:

$$S^2 = \frac{\sum_i (x_i - \bar{x})^2}{n}$$

where $$n$$ is the total number of spatial units. The statistic measures the similarity between the value at location $$i$$ and the values at neighboring locations, weighted according to their spatial proximity or neighborhood relationship.

The expected value under the null hypothesis (= there is no local spatial autocorrelation) equals:

$$E(I_i) = -\frac{\sum_j w_{ij}}{n-1}$$

where $$n$$ is the total number of spatial units and $$w_{ij}$$ represents the spatial weights.

The variance of $$I_i$$ is calculated as follows:

$$Var(I_i) = E(I_i^2) - [E(I_i)]^2$$

where $$E(I_i^2)$$ is the expected squared value of the local Moran's I statistic under the null hypothesis of spatial randomness.

For the significance test, the value of $$I_i$$ is converted into the following test statistic:

$$Z(I_i) = \frac{I_i - E(I_i)}{\sqrt{Var(I_i)}}$$

where $$I_i$$ is the observed local Moran's I statistic, $$E(I_i)$$ is its expected value under the null hypothesis, and $$Var(I_i)$$ is its variance. The resulting $$Z$$ score is used to assess whether the observed local spatial autocorrelation is statistically significant.

Depending on the combination of the attribute value at location $$i$$ and the values at neighboring locations, four types of spatial associations can be distinguished:

- **High-High (HH):** A spatial unit with a high value surrounded by neighboring spatial units with similarly high values. This indicates a local cluster of high values.
- **Low-Low (LL):** A spatial unit with a low value surroundd by neighboring spatial units with similarly low values. This indicates a local cluster of low values.
- **High-Low (HL):** A spatial unit with a high value surrounded by neighboring spatial units with low values. This indicates a spatial outlier.
- **Low-High (LH):** A spatial unit with a low value surrounded by neighboring spatial units with high values. This also indicates a spatial outlier.

Statistically significant HH and LL associations indicate local clusters of similar values, whereas significant HL and LH associations identify spatial outliers. The results may be visualized with a map.


## References

<a id="ref-1"></a>
[1] Griffith D (2009) 
Spatial Autocorrelation. 
In: Kitchin R, Thrift N (eds), *International Encyclopedia of Human Geography*, 308-316.

<a id="ref-2"></a>
[2] Lessler J, Salje H, Grabowski MK, Cummings DAT (2016) 
Measuring Spatial Dependence for Infectious Disease Epidemiology.
*PLoS ONE* 11(5), e0155249. [10.1371/journal.pone.0155249](https://doi.org/10.1371/journal.pone.0155249)

<a id="ref-3"></a>
[3] Rotejanaprasert C, Chinpong K, Lawson AB, Chienwichai P, Maude RJ (2024)
Evaluation and comparison of spatial cluster detection methods for improved decision making of disease surveillance: 
a case study of national dengue surveillance in Thailand. 
*BMC Medical Research Methodology* 24, 14. [10.1186/s12874-023-02135-9](https://doi.org/10.1186/s12874-023-02135-9)

<a id="ref-4"></a>
[4] Charaudeau S, Pakdaman K, Böelle PY (2014). 
Commuter Mobility and the Spread of Infectious Diseases: Application to Influenza in France. 
*PLOS ONE* 9(1), 1-9. [10.1371/journal.pone.0083002](https://doi.org/10.1371/journal.pone.0083002)

<a id="ref-5"></a>
[5] Charu V, Zeger S, Gog J, Bjørnstad ON, Kissler S, Simonsen L, Grenfell BT, Viboud, C (2017). 
Human mobility and the spatial transmission of influenza in the United States. 
*PLOS Computational Biology*, 13, 1-23. https://doi.org/10.1371/journal.pcbi.1005382.

<a id="ref-6"></a>
[6] Wieland T (2022) 
Spatial patterns of excess mortality in the first year of the COVID-19 pandemic in Germany. 
*European Journal of Geography*, 13(4), 18–33. [10.48088/ejg.t.wie.13.4.018.033](https://doi.org/10.48088/ejg.t.wie.13.4.018.033)

<a id="ref-7"></a>
[7] Ord JK, Getis A (1995) 
Local Spatial Autocorrelation Statistics: Distributional Issues and an Application. 
*Geographical Analysis* 27, 286-306. [10.1111/j.1538-4632.1995.tb00912.x](https://doi.org/10.1111/j.1538-4632.1995.tb00912.x)

<a id="ref-8"></a>
[8] Anselin L (1995) 
Local Indicators of Spatial Association — LISA. 
*Geographical Analysis*, 27(2), 93–115.
[10.1111/j.1538-4632.1995.tb00338.x](https://doi.org/10.1111/j.1538-4632.1995.tb00338.x)

<a id="ref-9"></a>
[9] Danek T, Weglinska E, Zareba M (2022) 
The influence of meteorological factors and terrain on air pollution concentration and migration: a geostatistical case study from Krakow, Poland. 
*Scientific Reports* 12, 11050. [10.1038/s41598-022-15160-3](https://doi.org/10.1038/s41598-022-15160-3)