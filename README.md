ANOVATS (ANOVA for small-sample time series data)
This package can be applicable to detect sifnificant difference between marine regions, such as polygone or strata.
This method draws inspiration from research conducted by the ICES North Sea Working Group, where examined ecological variability between
strata in the context of Integrated Ecosystem Assessment. The data typically include annual samples spanning a few decadess which limits the
scope of conventional time series analysis methods. This method investigates differences in homogeneity across the entire study area and
groups areas with similar average levels. These outputs provide objective support for expert insights and new perspectives.

This method has been developed from Goto, Y., Solvang, H.K., Taniguchi, M., and Falkenhaug, T.
Reference: arXiv:2511.08070v1

We provide two sets of implementations for the ANOVATS procedure, depending on whether you want to control the Family-Wise Error Rate (FWER):
* **Standard Implementation (No FWER control)**
  * `ANOVATS_functions.R`: Contains the core functions for the basic analysis pipeline described in Section 2.3 of the paper. Note that this standard procedure does not control the FWER.
  * `ANOVATS_example.R`: An example script demonstrating how to use the standard implementation.

* **FWER-Controlled Implementation**
  * `ANOVATS_functions_FWER.R`: Contains the modified functions that control the FWER using the graphical approach described in Remark 2.3.1 of the paper.
  * `ANOVATS_example_FWER.R`: An example script demonstrating the FWER-controlled procedure.
