# Molecular Modeling Analysis Toolkit 🧬

A comprehensive Python toolkit for analyzing molecular dynamics simulations, docking studies, and binding energy calculations. Developed based on BCMB/BINF/CHEM 8330: Macromolecular Simulations at the University of Georgia.

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## 🎯 Overview

This toolkit provides publication-quality visualization and analysis tools for:

- **Energy Minimization** - Convergence analysis and structure validation
- **MD Simulations** - RMSD, RMSF, energy trajectories, equilibration detection
- **Molecular Docking** - Score analysis, pose clustering, binding mode assessment
- **Binding Energy Calculations** - MM-GBSA analysis and energy decomposition
- **Structure Validation** - Ramachandran plots, quality metrics

## ✨ Features

- 📊 **Publication-Quality Plots** - Ready for papers and presentations
- 🔬 **Statistical Analysis** - Automated t-tests, ANOVA, correlations
- 🚀 **Batch Processing** - Analyze multiple systems at once
- 📈 **Comprehensive Metrics** - RMSD, energy, binding affinity, and more
- 🎨 **Customizable** - Easy to modify colors, styles, and parameters
- 📝 **Well-Documented** - Clear examples and detailed docstrings

## 🚀 Quick Start

### Installation

```bash
# Clone the repository
git clone https://github.com/Oluwaseun-O-Ajayi/molecular-modeling-toolkit.git
cd molecular-modeling-toolkit

# Install dependencies
pip install -r requirements.txt
```

### Basic Usage

```python
from md_analysis_toolkit import MDSimulationAnalyzer, BindingEnergyAnalyzer

# Analyze MD simulation
md = MDSimulationAnalyzer()
md.plot_rmsd_complete('data/rmsd.csv', save_path='results/rmsd_analysis.png')
md.plot_energy_trajectory('data/energy.csv', save_path='results/energy_analysis.png')

# Analyze binding energy
binding = BindingEnergyAnalyzer()
binding.analyze_mmgbsa('data/mmgbsa.csv', save_path='results/binding_energy.png')
```

### Complete Analysis Pipeline

```python
from md_analysis_toolkit import CompleteAnalysisPipeline

# Run complete analysis
pipeline = CompleteAnalysisPipeline(project_name='protein_ligand_study')
results = pipeline.run_complete_analysis({
    'emin_energy': 'data/energy_minimization.csv',
    'md_rmsd': 'data/md_rmsd.csv',
    'md_energy': 'data/md_energy.csv',
    'docking_scores': 'data/docking_scores.csv',
    'mmgbsa': 'data/mmgbsa_results.csv'
})
```

## 📋 Requirements

- Python 3.8+
- pandas >= 1.5.0
- matplotlib >= 3.6.0
- seaborn >= 0.12.0
- scipy >= 1.9.0
- numpy >= 1.23.0

## 📊 Input Data Format

The toolkit expects CSV files with specific column names:

### RMSD Data
```csv
Frame,RMSDCA,RMSDAll
0,0.123,0.145
1,0.134,0.156
...
```

### Energy Data
```csv
Step,Energy
0,-125678.45
1,-125690.12
...
```

### Docking Scores
```csv
Pose,Score,RMSD
1,-8.5,1.2
2,-7.8,2.1
...
```

### MM-GBSA Results
```csv
Frame,vdW,Electrostatic,PolarSolv,NonpolarSolv,DeltaG
0,-45.2,-12.3,25.6,-5.8,-37.7
1,-44.8,-13.1,26.2,-5.9,-37.6
...
```

## 🔬 Available Analyzers

### 1. StructureValidator
- Ramachandran plot generation
- Structure quality assessment
- Validation metrics

```python
from md_analysis_toolkit import StructureValidator

validator = StructureValidator()
validator.plot_ramachandran('phi_psi_angles.csv', save_path='ramachandran.png')
```

### 2. EnergyMinimizationAnalyzer
- Energy convergence analysis
- Force calculations
- Minimization quality assessment

```python
from md_analysis_toolkit import EnergyMinimizationAnalyzer

emin = EnergyMinimizationAnalyzer()
emin.plot_minimization_convergence('energy_min.csv', save_path='emin_convergence.png')
```

### 3. MDSimulationAnalyzer
- RMSD analysis with equilibration detection
- Energy trajectory analysis
- System stability assessment
- Moving averages and trend analysis

```python
from md_analysis_toolkit import MDSimulationAnalyzer

md = MDSimulationAnalyzer()
md.plot_rmsd_complete('rmsd.csv', equilibration_time=1000)
md.plot_energy_trajectory('energy.csv', window_size=100)
```

### 4. DockingAnalyzer
- Docking score distribution
- Top pose identification
- Score vs RMSD analysis
- Pose clustering

```python
from md_analysis_toolkit import DockingAnalyzer

dock = DockingAnalyzer()
top_poses = dock.analyze_docking_scores('docking_scores.csv', top_n=10)
```

### 5. BindingEnergyAnalyzer
- MM-GBSA calculations
- Energy component decomposition
- System comparison
- Binding affinity assessment

```python
from md_analysis_toolkit import BindingEnergyAnalyzer

binding = BindingEnergyAnalyzer()
binding.analyze_mmgbsa('mmgbsa.csv')

# Compare multiple systems
binding.compare_systems({
    'Wild Type': 'wt_mmgbsa.csv',
    'Mutant A': 'mutA_mmgbsa.csv',
    'Mutant B': 'mutB_mmgbsa.csv'
})
```

## 📁 Project Structure

```
molecular-modeling-toolkit/
├── md_analysis_toolkit.py    # Main toolkit
├── README.md                  # This file
├── requirements.txt           # Python dependencies
├── LICENSE                    # MIT License
├── .gitignore                # Git ignore rules
├── examples/                  # Example scripts
│   ├── example_md_analysis.py
│   ├── example_docking.py
│   └── example_mmgbsa.py
├── data/                      # Example data (not tracked)
│   └── README.md
└── results/                   # Output directory (not tracked)
    └── README.md
```

## 🎓 Based on Course Material

This toolkit was developed based on concepts from:

**BCMB/BINF/CHEM 8330: Macromolecular Simulations**
- University of Georgia
- Topics: Force Fields, Energy Minimization, MD Simulations, Molecular Docking, MM-GBSA

Key concepts implemented:
- ✅ Force field validation (Ramachandran plots, Z-scores)
- ✅ Energy minimization analysis
- ✅ MD trajectory analysis (RMSD, energy, stability)
- ✅ Automated molecular docking evaluation
- ✅ Binding free energy calculations (MM-GBSA)

## 📚 Example Workflows

### Workflow 1: Protein Stability Study

```python
from md_analysis_toolkit import MDSimulationAnalyzer

md = MDSimulationAnalyzer()

# Analyze RMSD to assess structural stability
md.plot_rmsd_complete('protein_rmsd.csv', 
                     equilibration_time=5000,
                     save_path='stability_rmsd.png')

# Check energy conservation
md.plot_energy_trajectory('protein_energy.csv',
                         save_path='stability_energy.png')
```

### Workflow 2: Drug-Protein Binding Study

```python
from md_analysis_toolkit import DockingAnalyzer, BindingEnergyAnalyzer

# Step 1: Analyze docking results
dock = DockingAnalyzer()
top_poses = dock.analyze_docking_scores('docking_results.csv', 
                                        top_n=5,
                                        save_path='docking_analysis.png')

# Step 2: Analyze binding energy
binding = BindingEnergyAnalyzer()
binding.analyze_mmgbsa('complex_mmgbsa.csv',
                      save_path='binding_energy.png')
```

### Workflow 3: Mutation Effect Study

```python
from md_analysis_toolkit import BindingEnergyAnalyzer

binding = BindingEnergyAnalyzer()

# Compare wild-type vs mutants
systems = {
    'Wild Type': 'wt_mmgbsa.csv',
    'Y123A': 'y123a_mmgbsa.csv',
    'W156F': 'w156f_mmgbsa.csv',
    'D89N': 'd89n_mmgbsa.csv'
}

binding.compare_systems(systems, save_path='mutation_comparison.png')
```

## 🛠️ Customization

### Adjust Plot Appearance

```python
# High-resolution for publications
md = MDSimulationAnalyzer(figsize=(12, 8), dpi=600)

# Quick preview (lower resolution)
md = MDSimulationAnalyzer(figsize=(8, 5), dpi=150)
```

### Modify Analysis Parameters

```python
# Adjust moving average window for smoothing
md.plot_energy_trajectory('energy.csv', window_size=200)  # Smoother

# Select more top poses for docking
dock.analyze_docking_scores('scores.csv', top_n=20)
```

## 🤝 Contributing

Contributions are welcome! If you have suggestions for improvements or find bugs:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## 🙏 Acknowledgments

- Developed for BCMB/BINF/CHEM 8330 at University of Georgia
- Inspired by real molecular modeling research workflows
- Thanks to the scientific Python community (NumPy, Pandas, Matplotlib, Seaborn)

## 📧 Contact

For questions or collaboration opportunities:
- **GitHub:** [@Oluwaseun-O-Ajayi](https://github.com/Oluwaseun-O-Ajayi)
- **Academic Email:** oluwaseun.ajayi@uga.edu
- **Personal Email:** seunolanikeajayi@gmail.com

## 📖 Citation

If you use this toolkit in your research, please cite:

```bibtex
@software{molecular_modeling_toolkit,
  author = {Oluwaseun O. Ajayi},
  title = {Molecular Modeling Analysis Toolkit},
  year = {2024},
  url = {https://github.com/Oluwaseun-O-Ajayi/molecular-modeling-toolkit}
}
```

---

**Made with ❤️ for computational chemistry and molecular modeling research**