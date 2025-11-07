# CHARMtools Documentation

**Single-cell Hi-C and Multi-omics Data Analysis and Visualization Toolkit**

[![Python](https://img.shields.io/badge/Python-3.7+-blue.svg)](https://www.python.org/)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Welcome to the CHARMtools documentation! CHARMtools is a comprehensive toolkit designed for single-cell Hi-C and multi-omics data analysis, providing end-to-end solutions from data preprocessing to advanced analysis and visualization.

## 📚 Documentation Structure

This documentation is organized into several sections to help you get started and make the most of CHARMtools:

### Getting Started
- **[Installation Guide](Installation-Guide)** – Environment setup and repository layout
- **[Quick Start](Quick-Start)** – Hands-on walkthrough with the current codebase

### Core Modules
- **[Cell3D Objects](Cell3D-Objects)** – Anatomy of the Cell3D and MultiCell3D classes
- **[Data Preprocessing](Data-Preprocessing)** – Clean and reformat `.pairs`/`.3dg` inputs
- **[Analysis Tools](Analysis-Tools)** – Scripts available under `analysis/`
- **[Utilities](Utilities)** – File I/O helpers and other support code

### Interface & Troubleshooting
- **[Command Line Interface](Command-Line-Interface)** – Running preprocessing commands
- **[Visualization](Visualization)** – Plots currently implemented in `cell3d_visualization`
- **[Troubleshooting](Troubleshooting)** – Common runtime and environment issues

## ✨ Key Features

### 🧬 3D Chromatin Structure Analysis
- Load and manipulate 3D genome structures
- Spatial analysis and clustering
- Structure visualization and export
- Multi-cell comparison and analysis

### 🔧 Data Preprocessing
- Clean promiscuous legs and artifacts
- Remove exon splicing contamination
- Filter isolated contact points
- Convert between data formats (3DG, pairs, etc.)

### 📊 Statistical Analysis
- Regression analysis and modeling
- TSS enrichment analysis
- Spatial statistical methods
- Differential analysis between conditions
- Single-cell specific analyses (scGAD, scAB)

### 🎨 Visualization
- Interactive 3D structure plots
- Contact matrix heatmaps
- Statistical plots and charts
- Customizable color schemes

### 🖥️ User-Friendly Interface
- Python API for programmatic access
- Command-line tools for batch processing
- Jupyter notebook integration
- Comprehensive documentation and examples

## 🚀 Quick Navigation

| I want to… | Go to… |
|------------|--------|
| Install or update CHARMtools | [Installation Guide](Installation-Guide) |
| Follow a minimal workflow | [Quick Start](Quick-Start) |
| Inspect Cell3D / MultiCell3D APIs | [Cell3D Objects](Cell3D-Objects) |
| Run preprocessing scripts | [Command Line Interface](Command-Line-Interface) |
| Understand included analyses | [Analysis Tools](Analysis-Tools) |
| Look up helper utilities | [Utilities](Utilities) |
| Troubleshoot failures | [Troubleshooting](Troubleshooting) |

## 📋 System Requirements

- **Python**: 3.7 or higher
- **Operating System**: Linux, macOS, Windows
- **Memory**: 8GB RAM minimum (16GB+ recommended for large datasets)
- **Storage**: 1GB for installation, additional space for data
- **Optional**: R environment for some analysis modules

## 🆘 Getting Help

If you need help or have questions:

1. **Check the documentation** - Most common questions are answered here
2. **Browse examples** - Use the code blocks in [Quick Start](Quick-Start) or [Analysis Tools](Analysis-Tools)
3. **Search issues** - Check [GitHub Issues](https://github.com/skelviper/CHARMtools/issues)
4. **Ask questions** - Open a new issue or discussion
5. **Contact us** - Email: skelviper@hotmail.com

## 📄 License

CHARMtools is released under the MIT License. See the [LICENSE](https://github.com/skelviper/CHARMtools/blob/main/LICENSE) file for details.

## 🙏 Acknowledgments

CHARMtools is developed and maintained by the CHARMtools development team. We thank all contributors and users for their support and feedback.

---

**Ready to get started?** Head over to the [Installation Guide](Installation-Guide) to begin your journey with CHARMtools!
