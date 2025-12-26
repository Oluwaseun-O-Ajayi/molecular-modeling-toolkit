"""
Comprehensive Molecular Modeling Analysis Toolkit
Based on BCMB/BINF/CHEM 8330 Macromolecular Simulations Course

This toolkit provides analysis functions for:
- Energy Minimization
- MD Simulations
- Molecular Docking
- MM-GBSA Binding Energy Calculations
- Structure Validation

Author: [Your Name]
Institution: University of Georgia
Date: 2024
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# Set publication-quality style
plt.style.use('seaborn-v0_8-whitegrid')
sns.set_palette("husl")


class StructureValidator:
    """
    Tools for validating protein structures (Lab 1, Week 4)
    - Ramachandran plot analysis
    - Z-score calculations
    - Structure quality metrics
    """
    
    def __init__(self):
        self.quality_thresholds = {
            'ramachandran_favored': 90.0,  # % in favored regions
            'ramachandran_allowed': 98.0,   # % in allowed regions
            'clashscore': 10.0,             # Lower is better
            'molprobity_score': 2.0         # Lower is better
        }
    
    def plot_ramachandran(self, phi_psi_csv, save_path=None):
        """
        Create Ramachandran plot from phi-psi angles.
        
        Args:
            phi_psi_csv: CSV with columns 'Residue', 'Phi', 'Psi'
            save_path: Path to save figure
        """
        data = pd.read_csv(phi_psi_csv)
        
        fig, ax = plt.subplots(figsize=(10, 10))
        
        # Create scatter plot with density coloring
        scatter = ax.scatter(data['Phi'], data['Psi'], 
                           c=data.index, cmap='viridis', 
                           alpha=0.6, s=50, edgecolors='black', linewidth=0.5)
        
        # Add favored regions (approximate)
        # Beta sheet region
        ax.add_patch(plt.Rectangle((-180, 90), 120, 90, 
                                   fill=True, alpha=0.1, color='green', 
                                   label='Favored Regions'))
        # Alpha helix region
        ax.add_patch(plt.Rectangle((-90, -60), 60, 90, 
                                   fill=True, alpha=0.1, color='green'))
        # Left-handed helix
        ax.add_patch(plt.Rectangle((30, 30), 90, 90, 
                                   fill=True, alpha=0.1, color='yellow', 
                                   label='Allowed Regions'))
        
        ax.set_xlabel('Phi (φ) [degrees]', fontsize=14, fontweight='bold')
        ax.set_ylabel('Psi (ψ) [degrees]', fontsize=14, fontweight='bold')
        ax.set_title('Ramachandran Plot', fontsize=16, fontweight='bold')
        ax.set_xlim(-180, 180)
        ax.set_ylim(-180, 180)
        ax.axhline(y=0, color='k', linestyle='--', alpha=0.3)
        ax.axvline(x=0, color='k', linestyle='--', alpha=0.3)
        ax.legend(loc='upper right')
        ax.grid(True, alpha=0.3)
        
        plt.colorbar(scatter, label='Residue Number')
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"✅ Ramachandran plot saved to: {save_path}")
        
        plt.show()
        
        # Calculate statistics
        favored = self._count_favored_residues(data)
        print(f"\n=== Ramachandran Statistics ===")
        print(f"Residues in favored regions: {favored:.1f}%")
        print(f"Quality threshold: {self.quality_thresholds['ramachandran_favored']}%")
        
        return data
    
    def _count_favored_residues(self, data):
        """Helper to count residues in favored regions"""
        # Simplified favored region calculation
        beta = ((data['Phi'] >= -180) & (data['Phi'] <= -60) & 
                (data['Psi'] >= 90) & (data['Psi'] <= 180)).sum()
        alpha = ((data['Phi'] >= -90) & (data['Phi'] <= -30) & 
                 (data['Psi'] >= -60) & (data['Psi'] <= 30)).sum()
        return ((beta + alpha) / len(data)) * 100


class EnergyMinimizationAnalyzer:
    """
    Analysis tools for energy minimization (Labs 1-2, Weeks 3-5)
    - Energy convergence plots
    - Force analysis
    - Structure comparison
    """
    
    def __init__(self, figsize=(10, 6), dpi=300):
        self.figsize = figsize
        self.dpi = dpi
    
    def plot_minimization_convergence(self, energy_csv, save_path=None):
        """
        Plot energy minimization convergence.
        
        Args:
            energy_csv: CSV with 'Step' and 'Energy' columns
            save_path: Optional path to save figure
        """
        data = pd.read_csv(energy_csv)
        
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
        
        # Energy vs Step
        ax1.plot(data['Step'], data['Energy'], 
                linewidth=2, color='steelblue')
        ax1.set_xlabel('Minimization Step', fontsize=12, fontweight='bold')
        ax1.set_ylabel('Energy (kcal/mol)', fontsize=12, fontweight='bold')
        ax1.set_title('Energy Minimization Convergence', 
                     fontsize=14, fontweight='bold')
        ax1.grid(True, alpha=0.3)
        ax1.ticklabel_format(style='plain', axis='y')
        
        # Energy change per step (gradient)
        energy_diff = np.diff(data['Energy'])
        ax2.plot(data['Step'][1:], energy_diff, 
                linewidth=1.5, color='darkred', alpha=0.7)
        ax2.axhline(y=0, color='black', linestyle='--', linewidth=1)
        ax2.set_xlabel('Minimization Step', fontsize=12, fontweight='bold')
        ax2.set_ylabel('ΔE (kcal/mol)', fontsize=12, fontweight='bold')
        ax2.set_title('Energy Change per Step', fontsize=14, fontweight='bold')
        ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=self.dpi, bbox_inches='tight')
            print(f"✅ Energy minimization plot saved to: {save_path}")
        
        plt.show()
        
        # Statistics
        initial_energy = data['Energy'].iloc[0]
        final_energy = data['Energy'].iloc[-1]
        energy_drop = initial_energy - final_energy
        
        print(f"\n=== Energy Minimization Summary ===")
        print(f"Initial Energy: {initial_energy:,.2f} kcal/mol")
        print(f"Final Energy: {final_energy:,.2f} kcal/mol")
        print(f"Energy Drop: {energy_drop:,.2f} kcal/mol ({(energy_drop/abs(initial_energy)*100):.2f}%)")
        print(f"Convergence: {'✅ Achieved' if abs(energy_diff[-10:].mean()) < 1 else '⚠️ May need more steps'}")
        
        return data


class MDSimulationAnalyzer:
    """
    MD simulation analysis tools (Labs 2-3, Weeks 6-8)
    - RMSD analysis
    - RMSF analysis  
    - Energy stability
    - Temperature/Pressure equilibration
    """
    
    def __init__(self, figsize=(10, 6), dpi=300):
        self.figsize = figsize
        self.dpi = dpi
    
    def plot_rmsd_complete(self, rmsd_csv, save_path=None, equilibration_time=None):
        """
        Comprehensive RMSD analysis with equilibration detection.
        
        Args:
            rmsd_csv: CSV with 'Frame', 'RMSDCA', 'RMSDAll' columns
            save_path: Optional save path
            equilibration_time: Frame number where equilibration ends
        """
        data = pd.read_csv(rmsd_csv)
        
        fig, axes = plt.subplots(2, 2, figsize=(15, 12))
        
        # 1. RMSD trajectory
        ax1 = axes[0, 0]
        ax1.plot(data['Frame'], data['RMSDCA'], 
                label='C-alpha RMSD', linewidth=2, alpha=0.8)
        ax1.plot(data['Frame'], data['RMSDAll'], 
                label='All-atom RMSD', linewidth=2, alpha=0.8, color='red')
        if equilibration_time:
            ax1.axvline(x=equilibration_time, color='green', 
                       linestyle='--', linewidth=2, label='Equilibration End')
        ax1.set_xlabel('Frame', fontsize=11, fontweight='bold')
        ax1.set_ylabel('RMSD (Å)', fontsize=11, fontweight='bold')
        ax1.set_title('RMSD Trajectory', fontsize=12, fontweight='bold')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        
        # 2. RMSD distribution
        ax2 = axes[0, 1]
        ax2.hist(data['RMSDCA'], bins=30, alpha=0.6, label='C-alpha', color='blue')
        ax2.hist(data['RMSDAll'], bins=30, alpha=0.6, label='All-atom', color='red')
        ax2.axvline(data['RMSDCA'].mean(), color='blue', 
                   linestyle='--', linewidth=2)
        ax2.axvline(data['RMSDAll'].mean(), color='red', 
                   linestyle='--', linewidth=2)
        ax2.set_xlabel('RMSD (Å)', fontsize=11, fontweight='bold')
        ax2.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax2.set_title('RMSD Distribution', fontsize=12, fontweight='bold')
        ax2.legend()
        ax2.grid(True, alpha=0.3, axis='y')
        
        # 3. Running average
        ax3 = axes[1, 0]
        window = 100
        rmsd_ma = data['RMSDCA'].rolling(window=window).mean()
        ax3.plot(data['Frame'], data['RMSDCA'], 
                alpha=0.3, color='gray', label='Raw')
        ax3.plot(data['Frame'], rmsd_ma, 
                linewidth=2.5, color='blue', 
                label=f'Moving Avg (window={window})')
        ax3.set_xlabel('Frame', fontsize=11, fontweight='bold')
        ax3.set_ylabel('C-alpha RMSD (Å)', fontsize=11, fontweight='bold')
        ax3.set_title('RMSD with Smoothing', fontsize=12, fontweight='bold')
        ax3.legend()
        ax3.grid(True, alpha=0.3)
        
        # 4. Statistical comparison
        ax4 = axes[1, 1]
        box_data = [data['RMSDCA'], data['RMSDAll']]
        bp = ax4.boxplot(box_data, labels=['C-alpha', 'All-atom'],
                        patch_artist=True, showmeans=True)
        bp['boxes'][0].set_facecolor('lightblue')
        bp['boxes'][1].set_facecolor('lightcoral')
        ax4.set_ylabel('RMSD (Å)', fontsize=11, fontweight='bold')
        ax4.set_title('RMSD Comparison', fontsize=12, fontweight='bold')
        ax4.grid(True, alpha=0.3, axis='y')
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=self.dpi, bbox_inches='tight')
            print(f"✅ RMSD analysis saved to: {save_path}")
        
        plt.show()
        
        # Statistics
        t_stat, p_value = stats.ttest_ind(data['RMSDAll'], data['RMSDCA'])
        
        print(f"\n=== MD RMSD Analysis ===")
        print(f"C-alpha RMSD: {data['RMSDCA'].mean():.3f} ± {data['RMSDCA'].std():.3f} Å")
        print(f"All-atom RMSD: {data['RMSDAll'].mean():.3f} ± {data['RMSDAll'].std():.3f} Å")
        print(f"t-test p-value: {p_value:.4e}")
        print(f"System stability: {'✅ Stable' if data['RMSDCA'].std() < 1.0 else '⚠️ Fluctuating'}")
        
        return data
    
    def plot_energy_trajectory(self, energy_csv, save_path=None):
        """
        Analyze energy trajectory from MD simulation.
        
        Args:
            energy_csv: CSV with 'Step' and 'Energy' (or 'Potential', 'Kinetic', 'Total')
            save_path: Optional save path
        """
        data = pd.read_csv(energy_csv)
        
        fig, axes = plt.subplots(2, 2, figsize=(15, 10))
        
        # Check what energy columns we have
        has_components = all(col in data.columns for col in ['Potential', 'Kinetic', 'Total'])
        
        if has_components:
            # Plot all energy components
            ax1 = axes[0, 0]
            ax1.plot(data['Step'], data['Total'], label='Total', linewidth=1.5)
            ax1.plot(data['Step'], data['Potential'], label='Potential', linewidth=1.5)
            ax1.plot(data['Step'], data['Kinetic'], label='Kinetic', linewidth=1.5)
            ax1.set_xlabel('Step', fontsize=11, fontweight='bold')
            ax1.set_ylabel('Energy (kcal/mol)', fontsize=11, fontweight='bold')
            ax1.set_title('Energy Components', fontsize=12, fontweight='bold')
            ax1.legend()
            ax1.grid(True, alpha=0.3)
            ax1.ticklabel_format(style='plain', axis='y')
            
            energy_col = 'Total'
        else:
            energy_col = 'Energy'
            ax1 = axes[0, 0]
            ax1.plot(data['Step'], data[energy_col], linewidth=1.5, color='steelblue')
            ax1.set_xlabel('Step', fontsize=11, fontweight='bold')
            ax1.set_ylabel('Energy (kcal/mol)', fontsize=11, fontweight='bold')
            ax1.set_title('Total Energy', fontsize=12, fontweight='bold')
            ax1.grid(True, alpha=0.3)
            ax1.ticklabel_format(style='plain', axis='y')
        
        # Energy distribution
        ax2 = axes[0, 1]
        ax2.hist(data[energy_col], bins=50, color='steelblue', alpha=0.7, edgecolor='black')
        ax2.axvline(data[energy_col].mean(), color='red', 
                   linestyle='--', linewidth=2, label=f"Mean: {data[energy_col].mean():.0f}")
        ax2.set_xlabel('Energy (kcal/mol)', fontsize=11, fontweight='bold')
        ax2.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax2.set_title('Energy Distribution', fontsize=12, fontweight='bold')
        ax2.legend()
        ax2.grid(True, alpha=0.3, axis='y')
        
        # Moving average
        ax3 = axes[1, 0]
        window = 100
        energy_ma = data[energy_col].rolling(window=window).mean()
        ax3.plot(data['Step'], data[energy_col], alpha=0.3, color='gray', label='Raw')
        ax3.plot(data['Step'], energy_ma, linewidth=2.5, color='red', 
                label=f'Moving Avg (window={window})')
        ax3.set_xlabel('Step', fontsize=11, fontweight='bold')
        ax3.set_ylabel('Energy (kcal/mol)', fontsize=11, fontweight='bold')
        ax3.set_title('Energy with Smoothing', fontsize=12, fontweight='bold')
        ax3.legend()
        ax3.grid(True, alpha=0.3)
        ax3.ticklabel_format(style='plain', axis='y')
        
        # Energy drift analysis
        ax4 = axes[1, 1]
        energy_diff = np.diff(data[energy_col])
        ax4.plot(data['Step'][1:], energy_diff, linewidth=1, alpha=0.6, color='darkgreen')
        ax4.axhline(y=0, color='black', linestyle='--', linewidth=1)
        ax4.set_xlabel('Step', fontsize=11, fontweight='bold')
        ax4.set_ylabel('ΔE (kcal/mol)', fontsize=11, fontweight='bold')
        ax4.set_title('Energy Fluctuations', fontsize=12, fontweight='bold')
        ax4.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=self.dpi, bbox_inches='tight')
            print(f"✅ Energy analysis saved to: {save_path}")
        
        plt.show()
        
        # Statistics
        print(f"\n=== MD Energy Analysis ===")
        print(f"Mean Energy: {data[energy_col].mean():,.2f} kcal/mol")
        print(f"Std Dev: {data[energy_col].std():,.2f} kcal/mol")
        print(f"Energy Range: {data[energy_col].max() - data[energy_col].min():,.2f} kcal/mol")
        print(f"Energy drift: {np.polyfit(data.index, data[energy_col], 1)[0]:.2f} kcal/mol per step")
        
        return data


class DockingAnalyzer:
    """
    Molecular docking analysis tools (Labs 3-4, Weeks 10-12)
    - Docking score analysis
    - Pose clustering
    - Binding mode visualization prep
    """
    
    def __init__(self, figsize=(10, 6), dpi=300):
        self.figsize = figsize
        self.dpi = dpi
    
    def analyze_docking_scores(self, scores_csv, save_path=None, top_n=10):
        """
        Analyze docking scores and identify best poses.
        
        Args:
            scores_csv: CSV with 'Pose', 'Score', 'RMSD' (optional) columns
            save_path: Optional save path
            top_n: Number of top poses to highlight
        """
        data = pd.read_csv(scores_csv)
        data = data.sort_values('Score')  # Lower score = better
        
        fig, axes = plt.subplots(2, 2, figsize=(15, 12))
        
        # 1. Score distribution
        ax1 = axes[0, 0]
        ax1.hist(data['Score'], bins=30, color='skyblue', 
                alpha=0.7, edgecolor='black')
        ax1.axvline(data['Score'].iloc[:top_n].mean(), 
                   color='red', linestyle='--', linewidth=2,
                   label=f'Top {top_n} Mean')
        ax1.set_xlabel('Docking Score', fontsize=11, fontweight='bold')
        ax1.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax1.set_title('Docking Score Distribution', fontsize=12, fontweight='bold')
        ax1.legend()
        ax1.grid(True, alpha=0.3, axis='y')
        
        # 2. Score vs Pose ranking
        ax2 = axes[0, 1]
        colors = ['red' if i < top_n else 'blue' for i in range(len(data))]
        ax2.scatter(range(len(data)), data['Score'], c=colors, alpha=0.6, s=50)
        ax2.set_xlabel('Pose Rank', fontsize=11, fontweight='bold')
        ax2.set_ylabel('Docking Score', fontsize=11, fontweight='bold')
        ax2.set_title(f'Score by Rank (Red = Top {top_n})', 
                     fontsize=12, fontweight='bold')
        ax2.grid(True, alpha=0.3)
        
        # 3. RMSD analysis (if available)
        if 'RMSD' in data.columns:
            ax3 = axes[1, 0]
            scatter = ax3.scatter(data['Score'], data['RMSD'], 
                                c=range(len(data)), cmap='viridis', 
                                s=80, alpha=0.7, edgecolors='black', linewidth=0.5)
            ax3.set_xlabel('Docking Score', fontsize=11, fontweight='bold')
            ax3.set_ylabel('RMSD from Reference (Å)', fontsize=11, fontweight='bold')
            ax3.set_title('Score vs RMSD', fontsize=12, fontweight='bold')
            ax3.grid(True, alpha=0.3)
            plt.colorbar(scatter, ax=ax3, label='Pose Index')
        else:
            axes[1, 0].text(0.5, 0.5, 'RMSD data not available', 
                          ha='center', va='center', fontsize=12)
            axes[1, 0].axis('off')
        
        # 4. Top poses comparison
        ax4 = axes[1, 1]
        top_poses = data.iloc[:top_n]
        ax4.bar(range(len(top_poses)), top_poses['Score'], 
               color='darkgreen', alpha=0.7, edgecolor='black')
        ax4.set_xlabel('Top Pose Index', fontsize=11, fontweight='bold')
        ax4.set_ylabel('Docking Score', fontsize=11, fontweight='bold')
        ax4.set_title(f'Top {top_n} Docking Poses', fontsize=12, fontweight='bold')
        ax4.grid(True, alpha=0.3, axis='y')
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=self.dpi, bbox_inches='tight')
            print(f"✅ Docking analysis saved to: {save_path}")
        
        plt.show()
        
        # Statistics
        print(f"\n=== Docking Analysis ===")
        print(f"Total poses analyzed: {len(data)}")
        print(f"Best score: {data['Score'].iloc[0]:.2f}")
        print(f"Top {top_n} mean score: {data['Score'].iloc[:top_n].mean():.2f} ± {data['Score'].iloc[:top_n].std():.2f}")
        print(f"Score range: {data['Score'].min():.2f} to {data['Score'].max():.2f}")
        if 'RMSD' in data.columns:
            print(f"Best pose RMSD: {data['RMSD'].iloc[0]:.2f} Å")
        
        return data.iloc[:top_n]


class BindingEnergyAnalyzer:
    """
    MM-GBSA and binding energy analysis (Labs 4-5, Weeks 13-16)
    - Free energy calculations
    - Energy component decomposition
    - Comparison across systems
    """
    
    def __init__(self, figsize=(10, 6), dpi=300):
        self.figsize = figsize
        self.dpi = dpi
    
    def analyze_mmgbsa(self, mmgbsa_csv, save_path=None):
        """
        Analyze MM-GBSA binding energy calculations.
        
        Args:
            mmgbsa_csv: CSV with energy components
            save_path: Optional save path
        """
        data = pd.read_csv(mmgbsa_csv)
        
        # Expected columns: Frame, vdW, Electrostatic, PolarSolv, NonpolarSolv, DeltaG
        energy_components = ['vdW', 'Electrostatic', 'PolarSolv', 'NonpolarSolv']
        
        fig, axes = plt.subplots(2, 2, figsize=(15, 12))
        
        # 1. Total binding energy over time
        ax1 = axes[0, 0]
        ax1.plot(data['Frame'], data['DeltaG'], 
                linewidth=2, color='darkblue', alpha=0.8)
        ax1.axhline(data['DeltaG'].mean(), color='red', 
                   linestyle='--', linewidth=2, 
                   label=f"Mean: {data['DeltaG'].mean():.2f} kcal/mol")
        ax1.fill_between(data['Frame'], 
                        data['DeltaG'].mean() - data['DeltaG'].std(),
                        data['DeltaG'].mean() + data['DeltaG'].std(),
                        alpha=0.2, color='red')
        ax1.set_xlabel('Frame', fontsize=11, fontweight='bold')
        ax1.set_ylabel('ΔG (kcal/mol)', fontsize=11, fontweight='bold')
        ax1.set_title('Binding Free Energy', fontsize=12, fontweight='bold')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        
        # 2. Energy component contributions
        ax2 = axes[0, 1]
        component_means = [data[comp].mean() for comp in energy_components]
        colors_comp = ['skyblue', 'lightcoral', 'lightgreen', 'lightyellow']
        bars = ax2.bar(energy_components, component_means, 
                      color=colors_comp, edgecolor='black', linewidth=1.5)
        ax2.axhline(y=0, color='black', linestyle='-', linewidth=1)
        ax2.set_ylabel('Energy (kcal/mol)', fontsize=11, fontweight='bold')
        ax2.set_title('Energy Component Contributions', fontsize=12, fontweight='bold')
        ax2.grid(True, alpha=0.3, axis='y')
        ax2.tick_params(axis='x', rotation=45)
        
        # Add values on bars
        for bar, val in zip(bars, component_means):
            height = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width()/2., height,
                    f'{val:.1f}', ha='center', va='bottom' if height > 0 else 'top',
                    fontweight='bold')
        
        # 3. Binding energy distribution
        ax3 = axes[1, 0]
        ax3.hist(data['DeltaG'], bins=30, color='purple', 
                alpha=0.6, edgecolor='black')
        ax3.axvline(data['DeltaG'].mean(), color='red', 
                   linestyle='--', linewidth=2, label='Mean')
        ax3.axvline(data['DeltaG'].median(), color='green', 
                   linestyle='--', linewidth=2, label='Median')
        ax3.set_xlabel('ΔG (kcal/mol)', fontsize=11, fontweight='bold')
        ax3.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax3.set_title('Binding Energy Distribution', fontsize=12, fontweight='bold')
        ax3.legend()
        ax3.grid(True, alpha=0.3, axis='y')
        
        # 4. Component correlation heatmap
        ax4 = axes[1, 1]
        correlation_cols = energy_components + ['DeltaG']
        corr_matrix = data[correlation_cols].corr()
        im = ax4.imshow(corr_matrix, cmap='coolwarm', aspect='auto', vmin=-1, vmax=1)
        ax4.set_xticks(range(len(correlation_cols)))
        ax4.set_yticks(range(len(correlation_cols)))
        ax4.set_xticklabels(correlation_cols, rotation=45, ha='right')
        ax4.set_yticklabels(correlation_cols)
        ax4.set_title('Energy Component Correlation', fontsize=12, fontweight='bold')
        
        # Add correlation values
        for i in range(len(correlation_cols)):
            for j in range(len(correlation_cols)):
                text = ax4.text