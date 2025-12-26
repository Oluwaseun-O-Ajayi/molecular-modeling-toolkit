"""
Example Usage of Molecular Modeling Analysis Toolkit

This script demonstrates how to use the toolkit for various analyses.
Uncomment the sections you want to run and provide your own data files.
"""

from md_analysis_toolkit import (
    StructureValidator,
    EnergyMinimizationAnalyzer,
    MDSimulationAnalyzer,
    DockingAnalyzer,
    BindingEnergyAnalyzer,
    CompleteAnalysisPipeline
)

print("""
╔═══════════════════════════════════════════════════════════════════╗
║     MOLECULAR MODELING ANALYSIS TOOLKIT - EXAMPLES                ║
╚═══════════════════════════════════════════════════════════════════╝
""")

# =============================================================================
# Example 1: Structure Validation
# =============================================================================
print("\n=== Example 1: Structure Validation ===\n")

# validator = StructureValidator()
# validator.plot_ramachandran('data/phi_psi_angles.csv', 
#                            save_path='results/ramachandran.png')


# =============================================================================
# Example 2: Energy Minimization Analysis
# =============================================================================
print("\n=== Example 2: Energy Minimization Analysis ===\n")

# emin = EnergyMinimizationAnalyzer()
# emin.plot_minimization_convergence('data/energy_minimization.csv',
#                                   save_path='results/emin_convergence.png')


# =============================================================================
# Example 3: MD Simulation Analysis
# =============================================================================
print("\n=== Example 3: MD Simulation Analysis ===\n")

# md = MDSimulationAnalyzer()

# # RMSD analysis
# md.plot_rmsd_complete('data/RMSDALLCA.csv',
#                      save_path='results/md_rmsd_analysis.png',
#                      equilibration_time=5000,  # Optional: mark equilibration point
#                      show_stats=True)

# # Energy analysis
# md.plot_energy_trajectory('data/EnergyAll.csv',
#                          save_path='results/md_energy_analysis.png',
#                          window_size=100)


# =============================================================================
# Example 4: Docking Analysis
# =============================================================================
print("\n=== Example 4: Molecular Docking Analysis ===\n")

# dock = DockingAnalyzer()

# # Analyze docking scores
# top_poses = dock.analyze_docking_scores('data/docking_scores.csv',
#                                        save_path='results/docking_analysis.png',
#                                        top_n=10)

# print(f"\nTop {len(top_poses)} poses identified:")
# print(top_poses[['Pose', 'Score']])


# =============================================================================
# Example 5: MM-GBSA Binding Energy Analysis
# =============================================================================
print("\n=== Example 5: MM-GBSA Binding Energy Analysis ===\n")

# binding = BindingEnergyAnalyzer()

# # Single system analysis
# binding.analyze_mmgbsa('data/mmgbsa_results.csv',
#                       save_path='results/mmgbsa_analysis.png')


# =============================================================================
# Example 6: Compare Multiple Systems
# =============================================================================
print("\n=== Example 6: Compare Multiple Systems ===\n")

# binding = BindingEnergyAnalyzer()

# # Compare wild-type vs mutants
# systems = {
#     'Wild Type': 'data/wt_mmgbsa.csv',
#     'Mutant Y123A': 'data/mut_y123a_mmgbsa.csv',
#     'Mutant W156F': 'data/mut_w156f_mmgbsa.csv'
# }

# binding.compare_systems(systems, 
#                        save_path='results/systems_comparison.png')


# =============================================================================
# Example 7: Complete Analysis Pipeline
# =============================================================================
print("\n=== Example 7: Complete Analysis Pipeline ===\n")
print("Run all analyses at once for a complete project report:\n")

# pipeline = CompleteAnalysisPipeline(
#     project_name='protein_ligand_study',
#     output_dir='results/complete_analysis'
# )

# results = pipeline.run_complete_analysis({
#     'emin_energy': 'data/energy_minimization.csv',
#     'md_rmsd': 'data/RMSDALLCA.csv',
#     'md_energy': 'data/EnergyAll.csv',
#     'docking_scores': 'data/docking_scores.csv',
#     'mmgbsa': 'data/mmgbsa_results.csv'
# })


# =============================================================================
# Example 8: Batch Processing Multiple Proteins
# =============================================================================
print("\n=== Example 8: Batch Processing ===\n")

# proteins = ['protein1', 'protein2', 'protein3']
# md = MDSimulationAnalyzer()

# for protein in proteins:
#     print(f"Processing {protein}...")
#     md.plot_rmsd_complete(f'data/{protein}_rmsd.csv',
#                          save_path=f'results/{protein}_rmsd.png')
#     md.plot_energy_trajectory(f'data/{protein}_energy.csv',
#                              save_path=f'results/{protein}_energy.png')


# =============================================================================
# Example 9: Custom Analysis with Different Parameters
# =============================================================================
print("\n=== Example 9: Custom Parameters ===\n")

# # High-resolution plots for publication
# md_hires = MDSimulationAnalyzer(figsize=(12, 8), dpi=600)
# md_hires.plot_rmsd_complete('data/RMSDALLCA.csv',
#                            save_path='results/publication_rmsd.png')

# # Quick preview with lower resolution
# md_preview = MDSimulationAnalyzer(figsize=(8, 5), dpi=150)
# md_preview.plot_rmsd_complete('data/RMSDALLCA.csv',
#                              save_path='results/preview_rmsd.png')

# # Adjust smoothing window for energy plots
# md.plot_energy_trajectory('data/energy.csv',
#                          window_size=200,  # Larger window = smoother
#                          save_path='results/energy_smooth.png')


# =============================================================================
print("""
╔═══════════════════════════════════════════════════════════════════╗
║     To use these examples:                                         ║
║     1. Uncomment the section you want to run                      ║
║     2. Replace the file paths with your actual data files         ║
║     3. Run: python example_usage.py                               ║
╚═══════════════════════════════════════════════════════════════════╝

Your data files should be in the 'data/' directory
Results will be saved to the 'results/' directory

For more information, see the README.md file or the docstrings in 
md_analysis_toolkit.py
""")