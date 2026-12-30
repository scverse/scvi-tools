# The scvi-tools ecosystem

scvi-tools is a library of probabilistic deep-learning models for single-cell omics data, together with the framework
to build new ones. Around it is a small family of packages and resources that cover spatial data, benchmarking,
pretrained models, and AI assistants.

:::{figure} figures/ecosystem.png
:align: center
:alt: Overview of the scvi-tools ecosystem, from input data, through the packages, to biological results.
:class: img-fluid

Data from many single-cell and spatial technologies goes in, and biological insight comes out. scvi-tools is at the
center, and the packages and resources around it extend what you can do with it.
:::

## Packages

  | Package            | What it is for                                                                                     | Links                                                                                                                                                      |
  | ------------------ | -------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
  | **scvi-tools**     | Models for single-cell RNA, multi-omic, and cytometry data, and the building blocks for new models | [Docs](https://docs.scvi-tools.org) · [GitHub](https://github.com/scverse/scvi-tools)                                                                      |
  | **scviva-tools**   | Models for spatial data, which study each cell in its tissue context                               | [Docs](https://docs.scviva-tools.org/en/latest/) · [GitHub](https://github.com/YosefLab/scviva-tools)                                                      |
  | **scib-metrics**   | Fast metrics to check how well a data integration worked                                           | [Docs](https://scib-metrics.readthedocs.io) · [GitHub](https://github.com/YosefLab/scib-metrics)                                                           |
  | **scvi-tools-mcp** | Gives AI assistants access to scvi-tools documentation, tutorials, and workflows                   | [Docs](https://scvi-tools-mcp.readthedocs.io) · [Guide](/user_guide/use_case/llm_assisted_analysis) · [GitHub](https://github.com/YosefLab/scvi-tools-mcp) |

The figure also shows two ways to get started quickly: our [tutorials](/tutorials/index) can be opened in Google Colab
and run in the browser, and [scvi-hub](https://huggingface.co/scvi-tools) offers pretrained models that you can reuse.

## Websites

- [scvi-tools.org](https://scvi-tools.org): the home of scvi-tools
- [scviva-tools.org](https://scviva-tools.org): the home of scviva-tools

## Who we are

- [Yosef Lab](https://yoseflab.github.io): the research group that leads the development of these packages
- [scverse](https://scverse.org): the community of open-source Python tools for single-cell analysis that scvi-tools is
  part of
