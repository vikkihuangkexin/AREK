# common/ — shared code

| Module | Content |
|---|---|
| [compositional.py](compositional.py) | domain restriction (16S, Bracken), SILVA genus labels, label-free filter, CLR |
| [models.py](models.py) | design, estimability gates, vectorised OLS with CR1 / HC3, wild cluster bootstrap, BH, within-study fits, LOSO |
| [diversity.py](diversity.py) | alpha diversity, Bray-Curtis / Aitchison, PERMANOVA within Study blocks, dispersion |
| [function_overlap.py](function_overlap.py) | MetaCyc categories, significance classes, hypergeometric test, effect agreement, effective number of features |
| [plotting.py](plotting.py) | figure style, forest plot, PNG + PDF export |
| [io.py](io.py) | example-data paths, deterministic TSV / JSON writers |

`models.py` and `compositional.py` are ports of the production library `03_main_analysis/production/lib.py` with the same rules.
