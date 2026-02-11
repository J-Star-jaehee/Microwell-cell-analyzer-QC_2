"""
Microwell Cell Analyzer - QC Web Application
=============================================
A Streamlit-based web application for analyzing cells in microwells
and generating QC reports.

To run locally:
    pip install streamlit opencv-python-headless scikit-image pandas matplotlib seaborn openpyxl xlsxwriter Pillow
    streamlit run app.py

To deploy on Streamlit Cloud:
    1. Push this code to GitHub
    2. Go to share.streamlit.io
    3. Connect your repository
    4. Deploy!
"""

import streamlit as st
import cv2
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
import matplotlib.gridspec as gridspec
import seaborn as sns
from skimage import measure
from PIL import Image
from datetime import datetime
import io
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# Page Configuration
# ============================================================
st.set_page_config(
    page_title="Microwell Cell Analyzer",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# ============================================================
# Custom CSS
# ============================================================
st.markdown("""
<style>
    .main-header {
        font-size: 2.5rem;
        font-weight: bold;
        color: #2c3e50;
        text-align: center;
        padding: 1rem 0;
    }
    .sub-header {
        font-size: 1.2rem;
        color: #7f8c8d;
        text-align: center;
        margin-bottom: 2rem;
    }
    .qc-pass {
        background-color: #27ae60;
        color: white;
        padding: 1rem 2rem;
        border-radius: 10px;
        font-size: 1.5rem;
        font-weight: bold;
        text-align: center;
    }
    .qc-fail {
        background-color: #e74c3c;
        color: white;
        padding: 1rem 2rem;
        border-radius: 10px;
        font-size: 1.5rem;
        font-weight: bold;
        text-align: center;
    }
    .metric-card {
        background-color: #f8f9fa;
        padding: 1rem;
        border-radius: 10px;
        border-left: 4px solid #3498db;
    }
    .stDownloadButton > button {
        width: 100%;
        background-color: #3498db;
        color: white;
    }
</style>
""", unsafe_allow_html=True)


# ============================================================
# Core Analysis Classes
# ============================================================
class QCCriteria:
    """Quality Control Criteria Class"""
    
    def __init__(self, mean_cells_per_well=1.0, single_cell_rate=80.0, well_occupancy=90.0):
        self.criteria = {
            'mean_cells_per_well': {
                'threshold': mean_cells_per_well,
                'priority': 1,
                'name': 'Mean Cells per Well',
                'unit': '',
                'comparison': '>='
            },
            'single_cell_well_rate': {
                'threshold': single_cell_rate,
                'priority': 2,
                'name': 'Single Cell Well Rate (1-3)',
                'unit': '%',
                'comparison': '>='
            },
            'well_occupancy_rate': {
                'threshold': well_occupancy,
                'priority': 3,
                'name': 'Well Occupancy Rate',
                'unit': '%',
                'comparison': '>='
            }
        }
    
    def evaluate(self, stats):
        """Perform QC evaluation"""
        results = {}
        all_pass = True
        
        for key, criterion in self.criteria.items():
            value = stats.get(key, 0)
            threshold = criterion['threshold']
            
            if criterion['comparison'] == '>=':
                passed = value >= threshold
            else:
                passed = value <= threshold
            
            results[key] = {
                'value': value,
                'threshold': threshold,
                'passed': passed,
                'priority': criterion['priority'],
                'name': criterion['name'],
                'unit': criterion['unit']
            }
            
            if not passed:
                all_pass = False
        
        return results, all_pass


class MicrowellCellAnalyzer:
    """Microwell Cell Analyzer with QC Features"""
    
    def __init__(self, um_per_pixel=1.5, qc_criteria=None):
        self.um_per_pixel = um_per_pixel
        self.image = None
        self.image_name = "Unknown"
        self.cells = []
        self.wells = []
        self.cell_mask = None
        self.qc_criteria = qc_criteria or QCCriteria()
        self.qc_results = None
        self.qc_passed = None
        
    def load_image(self, image_array, name="Unknown"):
        """Load image"""
        self.image_name = name
        
        if len(image_array.shape) == 2:
            self.image = cv2.cvtColor(image_array, cv2.COLOR_GRAY2RGB)
        else:
            self.image = image_array.copy()
        
        return self
    
    def detect_green_cells(self, hue_range=(35, 85), sat_min=50, val_min=50,
                          min_area=10, max_area=5000):
        """Detect green fluorescent cells"""
        hsv = cv2.cvtColor(self.image, cv2.COLOR_RGB2HSV)
        
        lower_green = np.array([hue_range[0], sat_min, val_min])
        upper_green = np.array([hue_range[1], 255, 255])
        mask = cv2.inRange(hsv, lower_green, upper_green)
        
        kernel = np.ones((3, 3), np.uint8)
        mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, kernel, iterations=1)
        mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel, iterations=2)
        
        labeled = measure.label(mask)
        regions = measure.regionprops(labeled, intensity_image=cv2.cvtColor(self.image, cv2.COLOR_RGB2GRAY))
        
        self.cells = []
        self.cell_mask = np.zeros_like(mask)
        
        for region in regions:
            area = region.area
            if min_area <= area <= max_area:
                cell_info = {
                    'centroid_y': region.centroid[0],
                    'centroid_x': region.centroid[1],
                    'area_pixels': area,
                    'area_um2': area * (self.um_per_pixel ** 2),
                    'equivalent_diameter_pixels': region.equivalent_diameter,
                    'equivalent_diameter_um': region.equivalent_diameter * self.um_per_pixel,
                    'perimeter': region.perimeter,
                    'eccentricity': region.eccentricity,
                    'mean_intensity': region.mean_intensity,
                    'well_id': None
                }
                self.cells.append(cell_info)
                self.cell_mask[labeled == region.label] = 255
        
        return self
    
    def detect_wells_by_circles(self, min_radius=None, max_radius=None):
        """Detect wells using Hough Circle Transform"""
        gray = cv2.cvtColor(self.image, cv2.COLOR_RGB2GRAY)
        
        if min_radius is None:
            min_radius = int(100 / self.um_per_pixel)
        if max_radius is None:
            max_radius = int(200 / self.um_per_pixel)
        
        blurred = cv2.GaussianBlur(gray, (9, 9), 2)
        
        circles = cv2.HoughCircles(
            blurred,
            cv2.HOUGH_GRADIENT,
            dp=1,
            minDist=int(250 / self.um_per_pixel),
            param1=50,
            param2=30,
            minRadius=min_radius,
            maxRadius=max_radius
        )
        
        self.wells = []
        if circles is not None:
            circles = np.uint16(np.around(circles))
            sorted_circles = sorted(circles[0, :], key=lambda c: (c[1] // 50, c[0]))
            
            for i, (x, y, r) in enumerate(sorted_circles):
                well_info = {
                    'well_id': i,
                    'center_x': float(x),
                    'center_y': float(y),
                    'radius': float(r),
                    'cell_count': 0,
                    'cells': []
                }
                self.wells.append(well_info)
        
        return self
    
    def detect_wells_by_grid(self, well_diameter_um=300, grid_spacing_um=300,
                            start_offset=(0, 0), grid_size=(8, 8)):
        """Define wells using grid pattern"""
        well_diameter_px = well_diameter_um / self.um_per_pixel
        spacing_px = grid_spacing_um / self.um_per_pixel
        
        self.wells = []
        well_id = 0
        
        for row in range(grid_size[0]):
            for col in range(grid_size[1]):
                center_x = start_offset[0] + col * spacing_px + well_diameter_px / 2
                center_y = start_offset[1] + row * spacing_px + well_diameter_px / 2
                
                if (0 <= center_x < self.image.shape[1] and 
                    0 <= center_y < self.image.shape[0]):
                    well_info = {
                        'well_id': well_id,
                        'row': row,
                        'col': col,
                        'center_x': center_x,
                        'center_y': center_y,
                        'radius': well_diameter_px / 2,
                        'cell_count': 0,
                        'cells': []
                    }
                    self.wells.append(well_info)
                    well_id += 1
        
        return self
    
    def assign_cells_to_wells(self):
        """Assign cells to wells"""
        for well in self.wells:
            well['cell_count'] = 0
            well['cells'] = []
        
        for cell in self.cells:
            cell['well_id'] = None
        
        for cell in self.cells:
            cx, cy = cell['centroid_x'], cell['centroid_y']
            
            for well in self.wells:
                wx, wy = well['center_x'], well['center_y']
                radius = well['radius']
                
                distance = np.sqrt((cx - wx)**2 + (cy - wy)**2)
                if distance <= radius:
                    cell['well_id'] = well['well_id']
                    well['cells'].append(cell)
                    well['cell_count'] += 1
                    break
        
        return self
    
    def get_cell_dataframe(self):
        """Get cell data as DataFrame"""
        return pd.DataFrame(self.cells)
    
    def get_well_summary(self):
        """Get well summary as DataFrame"""
        summary = []
        for well in self.wells:
            well_data = {
                'well_id': well['well_id'],
                'center_x': well['center_x'],
                'center_y': well['center_y'],
                'cell_count': well['cell_count']
            }
            
            if well['cells']:
                areas = [c['area_um2'] for c in well['cells']]
                diameters = [c['equivalent_diameter_um'] for c in well['cells']]
                well_data.update({
                    'mean_cell_area_um2': np.mean(areas),
                    'std_cell_area_um2': np.std(areas),
                    'mean_cell_diameter_um': np.mean(diameters),
                    'std_cell_diameter_um': np.std(diameters)
                })
            else:
                well_data.update({
                    'mean_cell_area_um2': 0,
                    'std_cell_area_um2': 0,
                    'mean_cell_diameter_um': 0,
                    'std_cell_diameter_um': 0
                })
            summary.append(well_data)
        
        return pd.DataFrame(summary)
    
    def get_statistics(self):
        """Get overall statistics"""
        if not self.cells:
            return {'total_cells': 0, 'total_wells': len(self.wells)}
        
        df = self.get_cell_dataframe()
        
        stats = {
            'total_cells': len(self.cells),
            'total_wells': len(self.wells),
            'cell_area_mean_um2': df['area_um2'].mean(),
            'cell_area_std_um2': df['area_um2'].std(),
            'cell_area_median_um2': df['area_um2'].median(),
            'cell_diameter_mean_um': df['equivalent_diameter_um'].mean(),
            'cell_diameter_std_um': df['equivalent_diameter_um'].std(),
            'cell_diameter_median_um': df['equivalent_diameter_um'].median(),
        }
        
        if self.wells:
            cell_counts = [w['cell_count'] for w in self.wells]
            
            stats['mean_cells_per_well'] = np.mean(cell_counts)
            stats['std_cells_per_well'] = np.std(cell_counts)
            
            occupied_wells = sum(1 for c in cell_counts if c > 0)
            stats['well_occupancy_rate'] = occupied_wells / len(self.wells) * 100
            
            single_cell_wells = sum(1 for c in cell_counts if 1 <= c <= 3)
            stats['single_cell_well_rate'] = single_cell_wells / len(self.wells) * 100
            
            stats['empty_wells'] = sum(1 for c in cell_counts if c == 0)
            stats['single_cell_wells'] = sum(1 for c in cell_counts if c == 1)
            stats['double_cell_wells'] = sum(1 for c in cell_counts if c == 2)
            stats['triple_cell_wells'] = sum(1 for c in cell_counts if c == 3)
            stats['multi_cell_wells'] = sum(1 for c in cell_counts if c > 3)
        
        return stats
    
    def run_qc_evaluation(self):
        """Run QC evaluation"""
        stats = self.get_statistics()
        self.qc_results, self.qc_passed = self.qc_criteria.evaluate(stats)
        return self.qc_results, self.qc_passed
    
    def _get_well_grid_positions(self):
        """Calculate grid positions for wells"""
        if not self.wells:
            return {}
        
        centers_x = [w['center_x'] for w in self.wells]
        centers_y = [w['center_y'] for w in self.wells]
        
        if len(self.wells) > 1:
            unique_x = sorted(set([round(x, -1) for x in centers_x]))
            unique_y = sorted(set([round(y, -1) for y in centers_y]))
            
            spacing_x = np.median(np.diff(unique_x)) if len(unique_x) > 1 else 100
            spacing_y = np.median(np.diff(unique_y)) if len(unique_y) > 1 else 100
        else:
            spacing_x = spacing_y = 100
        
        min_x, min_y = min(centers_x), min(centers_y)
        
        grid_positions = {}
        for well in self.wells:
            col = int(round((well['center_x'] - min_x) / spacing_x)) if spacing_x > 0 else 0
            row = int(round((well['center_y'] - min_y) / spacing_y)) if spacing_y > 0 else 0
            grid_positions[well['well_id']] = {'row': row, 'col': col}
        
        return grid_positions
    
    def create_detection_image(self):
        """Create detection result image"""
        fig, ax = plt.subplots(1, 1, figsize=(10, 8))
        ax.imshow(self.image)
        
        for well in self.wells:
            color = '#2ecc71' if well['cell_count'] > 0 else '#e74c3c'
            circle = Circle((well['center_x'], well['center_y']), well['radius'],
                           fill=False, color=color, linewidth=2, linestyle='--')
            ax.add_patch(circle)
            
            ax.text(well['center_x'], well['center_y'], 
                   f"{well['cell_count']}", 
                   ha='center', va='center', fontsize=10, color='yellow',
                   fontweight='bold')
        
        for cell in self.cells:
            ax.plot(cell['centroid_x'], cell['centroid_y'], 'r+', markersize=8, markeredgewidth=2)
        
        ax.set_title('Detection Result', fontsize=14, fontweight='bold')
        ax.axis('off')
        plt.tight_layout()
        
        return fig
    
    def create_heatmap(self):
        """Create well occupancy heatmap"""
        grid_positions = self._get_well_grid_positions()
        
        if not self.wells or not grid_positions:
            return None
        
        max_row = max(gp['row'] for gp in grid_positions.values()) + 1
        max_col = max(gp['col'] for gp in grid_positions.values()) + 1
        
        heatmap_data = np.full((max_row, max_col), np.nan)
        
        for well in self.wells:
            gp = grid_positions[well['well_id']]
            row, col = gp['row'], gp['col']
            heatmap_data[row, col] = well['cell_count']
        
        fig, ax = plt.subplots(1, 1, figsize=(8, 6))
        
        mask = np.isnan(heatmap_data)
        sns.heatmap(heatmap_data, annot=True, fmt='.0f', cmap='RdYlGn',
                   ax=ax, cbar_kws={'label': 'Cell Count'}, 
                   vmin=0, mask=mask, annot_kws={'fontsize': 10})
        
        ax.set_xlabel('Column', fontsize=12)
        ax.set_ylabel('Row', fontsize=12)
        ax.set_title('Well Occupancy Heatmap', fontsize=14, fontweight='bold')
        plt.tight_layout()
        
        return fig
    
    def create_size_distribution(self):
        """Create cell size distribution plot"""
        if not self.cells:
            return None
        
        fig, ax = plt.subplots(1, 1, figsize=(8, 5))
        
        diameters = [c['equivalent_diameter_um'] for c in self.cells]
        ax.hist(diameters, bins=25, color='#3498db', alpha=0.7, edgecolor='white')
        ax.axvline(np.mean(diameters), color='#e74c3c', linestyle='--', linewidth=2,
                  label=f'Mean: {np.mean(diameters):.1f} um')
        ax.axvline(np.median(diameters), color='#f39c12', linestyle=':', linewidth=2,
                  label=f'Median: {np.median(diameters):.1f} um')
        
        ax.set_xlabel('Cell Diameter (um)', fontsize=12)
        ax.set_ylabel('Count', fontsize=12)
        ax.set_title('Cell Size Distribution', fontsize=14, fontweight='bold')
        ax.legend()
        plt.tight_layout()
        
        return fig
    
    def create_well_distribution(self):
        """Create cells per well distribution plot"""
        if not self.wells:
            return None
        
        fig, ax = plt.subplots(1, 1, figsize=(8, 5))
        
        cell_counts = [w['cell_count'] for w in self.wells]
        unique_counts = sorted(set(cell_counts))
        count_freq = [cell_counts.count(c) for c in unique_counts]
        
        colors = []
        for c in unique_counts:
            if 1 <= c <= 3:
                colors.append('#2ecc71')
            elif c == 0:
                colors.append('#e74c3c')
            else:
                colors.append('#95a5a6')
        
        bars = ax.bar(unique_counts, count_freq, color=colors, alpha=0.8, edgecolor='white')
        ax.set_xlabel('Cells per Well', fontsize=12)
        ax.set_ylabel('Number of Wells', fontsize=12)
        ax.set_title('Cell Distribution per Well', fontsize=14, fontweight='bold')
        ax.set_xticks(unique_counts)
        
        for bar, freq in zip(bars, count_freq):
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.3,
                   str(freq), ha='center', va='bottom', fontsize=10)
        
        plt.tight_layout()
        return fig
    
    def create_pie_chart(self):
        """Create well category pie chart"""
        stats = self.get_statistics()
        
        if not self.wells:
            return None
        
        fig, ax = plt.subplots(1, 1, figsize=(8, 6))
        
        categories = [
            ('Empty (0)', stats.get('empty_wells', 0), '#e74c3c'),
            ('Single (1)', stats.get('single_cell_wells', 0), '#2ecc71'),
            ('Double (2)', stats.get('double_cell_wells', 0), '#27ae60'),
            ('Triple (3)', stats.get('triple_cell_wells', 0), '#1e8449'),
            ('Multi (>3)', stats.get('multi_cell_wells', 0), '#95a5a6'),
        ]
        
        labels = [c[0] for c in categories if c[1] > 0]
        sizes = [c[1] for c in categories if c[1] > 0]
        colors = [c[2] for c in categories if c[1] > 0]
        
        if sizes:
            wedges, texts, autotexts = ax.pie(sizes, labels=labels, colors=colors,
                                              autopct='%1.1f%%', startangle=90,
                                              explode=[0.02]*len(sizes))
            for autotext in autotexts:
                autotext.set_fontsize(10)
        
        ax.set_title('Well Category Distribution', fontsize=14, fontweight='bold')
        plt.tight_layout()
        
        return fig


# ============================================================
# Excel Report Generation
# ============================================================
def create_excel_report(analyzer):
    """Generate Excel report"""
    stats = analyzer.get_statistics()
    
    if analyzer.qc_results is None:
        analyzer.run_qc_evaluation()
    
    output = io.BytesIO()
    
    with pd.ExcelWriter(output, engine='xlsxwriter') as writer:
        workbook = writer.book
        
        # Formats
        header_format = workbook.add_format({
            'bold': True, 'bg_color': '#2c3e50', 'font_color': 'white',
            'align': 'center', 'valign': 'vcenter', 'border': 1
        })
        pass_format = workbook.add_format({
            'bold': True, 'bg_color': '#27ae60', 'font_color': 'white',
            'align': 'center', 'valign': 'vcenter', 'border': 1, 'font_size': 14
        })
        fail_format = workbook.add_format({
            'bold': True, 'bg_color': '#e74c3c', 'font_color': 'white',
            'align': 'center', 'valign': 'vcenter', 'border': 1, 'font_size': 14
        })
        pass_cell = workbook.add_format({'bg_color': '#d5f5e3', 'align': 'center', 'border': 1})
        fail_cell = workbook.add_format({'bg_color': '#fadbd8', 'align': 'center', 'border': 1})
        title_format = workbook.add_format({'bold': True, 'font_size': 16, 'align': 'center'})
        subtitle_format = workbook.add_format({
            'bold': True, 'font_size': 12, 'bg_color': '#3498db', 'font_color': 'white',
            'align': 'left', 'border': 1
        })
        normal_format = workbook.add_format({'align': 'center', 'border': 1})
        
        # Sheet 1: QC Summary
        ws = workbook.add_worksheet('QC Summary')
        ws.set_column('A:A', 5)
        ws.set_column('B:B', 30)
        ws.set_column('C:F', 18)
        
        ws.merge_range('B2:F2', 'Microwell Cell Analysis - QC Report', title_format)
        ws.write('B4', 'Image Name:', subtitle_format)
        ws.merge_range('C4:F4', analyzer.image_name, normal_format)
        ws.write('B5', 'Analysis Date:', subtitle_format)
        ws.merge_range('C5:F5', datetime.now().strftime('%Y-%m-%d %H:%M:%S'), normal_format)
        
        ws.write('B7', 'Overall QC Result:', subtitle_format)
        overall_fmt = pass_format if analyzer.qc_passed else fail_format
        ws.merge_range('C7:F7', 'PASS' if analyzer.qc_passed else 'FAIL', overall_fmt)
        
        # QC details
        ws.write('B9', 'Priority', header_format)
        ws.write('C9', 'QC Metric', header_format)
        ws.write('D9', 'Measured Value', header_format)
        ws.write('E9', 'Threshold', header_format)
        ws.write('F9', 'Result', header_format)
        
        sorted_results = sorted(analyzer.qc_results.items(), key=lambda x: x[1]['priority'])
        for i, (key, result) in enumerate(sorted_results):
            row = 10 + i
            cell_fmt = pass_cell if result['passed'] else fail_cell
            ws.write(f'B{row}', f"{result['priority']}st" if result['priority'] == 1 else f"{result['priority']}nd" if result['priority'] == 2 else f"{result['priority']}rd", cell_fmt)
            ws.write(f'C{row}', result['name'], cell_fmt)
            ws.write(f'D{row}', f"{result['value']:.2f}{result['unit']}", cell_fmt)
            ws.write(f'E{row}', f">= {result['threshold']}{result['unit']}", cell_fmt)
            ws.write(f'F{row}', 'PASS' if result['passed'] else 'FAIL', cell_fmt)
        
        # Statistics
        ws.write('B14', 'Analysis Statistics', subtitle_format)
        ws.merge_range('C14:F14', '', subtitle_format)
        
        stat_items = [
            ('Total Cells', stats.get('total_cells', 0), ''),
            ('Total Wells', stats.get('total_wells', 0), ''),
            ('Mean Cells/Well', stats.get('mean_cells_per_well', 0), ''),
            ('Well Occupancy Rate', stats.get('well_occupancy_rate', 0), '%'),
            ('Single Cell Well Rate (1-3)', stats.get('single_cell_well_rate', 0), '%'),
            ('Cell Diameter Mean', stats.get('cell_diameter_mean_um', 0), 'um'),
            ('Cell Diameter Std', stats.get('cell_diameter_std_um', 0), 'um'),
            ('Cell Area Mean', stats.get('cell_area_mean_um2', 0), 'um2'),
        ]
        
        for i, (name, value, unit) in enumerate(stat_items):
            row = 15 + i
            ws.write(f'B{row}', name, normal_format)
            if isinstance(value, float):
                ws.write(f'C{row}', f"{value:.2f} {unit}", normal_format)
            else:
                ws.write(f'C{row}', f"{value} {unit}", normal_format)
        
        # Sheet 2: Cell Data
        cell_df = analyzer.get_cell_dataframe()
        if not cell_df.empty:
            cell_export = cell_df[['well_id', 'centroid_x', 'centroid_y', 
                                   'area_um2', 'equivalent_diameter_um', 
                                   'eccentricity', 'mean_intensity']].copy()
            cell_export.columns = ['Well ID', 'X (px)', 'Y (px)', 
                                   'Area (um2)', 'Diameter (um)', 
                                   'Eccentricity', 'Mean Intensity']
            cell_export.to_excel(writer, sheet_name='Cell Data', index=False)
        
        # Sheet 3: Well Data
        well_df = analyzer.get_well_summary()
        if not well_df.empty:
            well_export = well_df.copy()
            well_export.columns = ['Well ID', 'X (px)', 'Y (px)', 'Cell Count',
                                   'Mean Area (um2)', 'Std Area',
                                   'Mean Diameter (um)', 'Std Diameter']
            well_export.to_excel(writer, sheet_name='Well Data', index=False)
    
    output.seek(0)
    return output


# ============================================================
# Streamlit App
# ============================================================
def main():
    # Header
    st.markdown('<div class="main-header">🔬 Microwell Cell Analyzer</div>', unsafe_allow_html=True)
    st.markdown('<div class="sub-header">Automated QC Analysis for Single-Cell Microwell Arrays</div>', unsafe_allow_html=True)
    
    # Sidebar - Parameters
    with st.sidebar:
        st.header("⚙️ Analysis Parameters")
        
        st.subheader("Scale Settings")
        scale_bar_um = st.number_input("Scale Bar Length (um)", value=300, min_value=1)
        scale_bar_pixels = st.number_input("Scale Bar Length (pixels)", value=200, min_value=1)
        um_per_pixel = scale_bar_um / scale_bar_pixels
        st.info(f"Scale: {um_per_pixel:.3f} um/pixel")
        
        st.subheader("Cell Detection")
        col1, col2 = st.columns(2)
        with col1:
            hue_min = st.slider("Hue Min", 0, 90, 35)
            sat_min = st.slider("Saturation Min", 0, 255, 50)
        with col2:
            hue_max = st.slider("Hue Max", 0, 90, 85)
            val_min = st.slider("Value Min", 0, 255, 50)
        
        col3, col4 = st.columns(2)
        with col3:
            min_cell_area = st.number_input("Min Cell Area (px)", value=10, min_value=1)
        with col4:
            max_cell_area = st.number_input("Max Cell Area (px)", value=5000, min_value=1)
        
        st.subheader("QC Criteria")
        qc_mean_cells = st.number_input("Mean Cells/Well >=", value=1.0, min_value=0.0, step=0.1)
        qc_single_rate = st.number_input("Single Cell Rate (%) >=", value=80.0, min_value=0.0, max_value=100.0)
        qc_occupancy = st.number_input("Well Occupancy (%) >=", value=90.0, min_value=0.0, max_value=100.0)
        
        st.subheader("Well Detection Mode")
        well_mode = st.radio("Detection Method", ["Automatic (Hough Circle)", "Manual Grid"])
        
        if well_mode == "Manual Grid":
            st.subheader("Grid Settings")
            grid_start_x = st.number_input("Start X (px)", value=50)
            grid_start_y = st.number_input("Start Y (px)", value=50)
            grid_rows = st.number_input("Rows", value=8, min_value=1)
            grid_cols = st.number_input("Columns", value=8, min_value=1)
            grid_spacing = st.number_input("Spacing (um)", value=300)
    
    # Main content
    st.header("📤 Upload Images")
    
    uploaded_files = st.file_uploader(
        "Drag and drop microwell images here",
        type=['png', 'jpg', 'jpeg', 'tif', 'tiff'],
        accept_multiple_files=True
    )
    
    if uploaded_files:
        # Process each image
        all_results = []
        
        for uploaded_file in uploaded_files:
            st.markdown("---")
            st.subheader(f"📷 {uploaded_file.name}")
            
            # Load image
            image = Image.open(uploaded_file)
            image_array = np.array(image)
            
            # Initialize analyzer
            qc_criteria = QCCriteria(
                mean_cells_per_well=qc_mean_cells,
                single_cell_rate=qc_single_rate,
                well_occupancy=qc_occupancy
            )
            
            analyzer = MicrowellCellAnalyzer(um_per_pixel=um_per_pixel, qc_criteria=qc_criteria)
            analyzer.load_image(image_array, name=uploaded_file.name)
            
            # Detect cells
            analyzer.detect_green_cells(
                hue_range=(hue_min, hue_max),
                sat_min=sat_min,
                val_min=val_min,
                min_area=min_cell_area,
                max_area=max_cell_area
            )
            
            # Detect wells
            if well_mode == "Automatic (Hough Circle)":
                analyzer.detect_wells_by_circles(
                    min_radius=int(120 / um_per_pixel),
                    max_radius=int(180 / um_per_pixel)
                )
            else:
                analyzer.detect_wells_by_grid(
                    well_diameter_um=300,
                    grid_spacing_um=grid_spacing,
                    start_offset=(grid_start_x, grid_start_y),
                    grid_size=(grid_rows, grid_cols)
                )
            
            if analyzer.wells:
                analyzer.assign_cells_to_wells()
            
            # Run QC
            analyzer.run_qc_evaluation()
            stats = analyzer.get_statistics()
            
            # Display QC Result
            col_qc1, col_qc2, col_qc3 = st.columns([2, 1, 1])
            
            with col_qc1:
                if analyzer.qc_passed:
                    st.markdown('<div class="qc-pass">✅ QC PASSED</div>', unsafe_allow_html=True)
                else:
                    st.markdown('<div class="qc-fail">❌ QC FAILED</div>', unsafe_allow_html=True)
            
            with col_qc2:
                st.metric("Total Cells", stats.get('total_cells', 0))
            
            with col_qc3:
                st.metric("Total Wells", stats.get('total_wells', 0))
            
            # QC Metrics
            st.subheader("📊 QC Metrics")
            
            col_m1, col_m2, col_m3 = st.columns(3)
            
            sorted_results = sorted(analyzer.qc_results.items(), key=lambda x: x[1]['priority'])
            priority_labels = ['1st', '2nd', '3rd']
            
            for i, (col, (key, result)) in enumerate(zip([col_m1, col_m2, col_m3], sorted_results)):
                with col:
                    status = "✅" if result['passed'] else "❌"
                    st.markdown(f"**{priority_labels[i]}: {result['name']}**")
                    st.markdown(f"Value: **{result['value']:.2f}{result['unit']}** (Threshold: >= {result['threshold']}{result['unit']}) {status}")
            
            # Visualizations
            st.subheader("📈 Visualizations")
            
            tab1, tab2, tab3, tab4, tab5 = st.tabs(["Detection Result", "Heatmap", "Cell Size", "Well Distribution", "Pie Chart"])
            
            with tab1:
                fig_detect = analyzer.create_detection_image()
                st.pyplot(fig_detect)
                plt.close(fig_detect)
            
            with tab2:
                fig_heat = analyzer.create_heatmap()
                if fig_heat:
                    st.pyplot(fig_heat)
                    plt.close(fig_heat)
            
            with tab3:
                fig_size = analyzer.create_size_distribution()
                if fig_size:
                    st.pyplot(fig_size)
                    plt.close(fig_size)
            
            with tab4:
                fig_well = analyzer.create_well_distribution()
                if fig_well:
                    st.pyplot(fig_well)
                    plt.close(fig_well)
            
            with tab5:
                fig_pie = analyzer.create_pie_chart()
                if fig_pie:
                    st.pyplot(fig_pie)
                    plt.close(fig_pie)
            
            # Download Excel Report
            st.subheader("📥 Download Report")
            
            excel_data = create_excel_report(analyzer)
            
            st.download_button(
                label="📊 Download Excel Report",
                data=excel_data,
                file_name=f"QC_Report_{uploaded_file.name.split('.')[0]}.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
            )
            
            # Store results for batch summary
            all_results.append({
                'Image': uploaded_file.name,
                'Cells': stats.get('total_cells', 0),
                'Wells': stats.get('total_wells', 0),
                'Mean Cells/Well': stats.get('mean_cells_per_well', 0),
                'Occupancy (%)': stats.get('well_occupancy_rate', 0),
                'Single Cell (%)': stats.get('single_cell_well_rate', 0),
                'QC Result': 'PASS' if analyzer.qc_passed else 'FAIL'
            })
        
        # Batch Summary
        if len(all_results) > 1:
            st.markdown("---")
            st.header("📋 Batch Summary")
            
            summary_df = pd.DataFrame(all_results)
            
            # Style the dataframe
            def highlight_qc(val):
                if val == 'PASS':
                    return 'background-color: #d5f5e3'
                elif val == 'FAIL':
                    return 'background-color: #fadbd8'
                return ''
            
            styled_df = summary_df.style.applymap(highlight_qc, subset=['QC Result'])
            st.dataframe(styled_df, use_container_width=True)
            
            # Overall statistics
            pass_count = sum(1 for r in all_results if r['QC Result'] == 'PASS')
            st.success(f"Overall PASS Rate: {pass_count}/{len(all_results)} ({pass_count/len(all_results)*100:.1f}%)")
    
    else:
        # Show instructions when no file is uploaded
        st.info("👆 Upload microwell images to begin analysis")
        
        with st.expander("📖 How to Use"):
            st.markdown("""
            ### Quick Start Guide
            
            1. **Upload Images**: Drag and drop your microwell images (PNG, JPG, TIFF)
            2. **Adjust Parameters**: Use the sidebar to fine-tune detection settings
            3. **Review Results**: Check QC status and visualizations
            4. **Download Report**: Get detailed Excel report for each image
            
            ### QC Criteria
            
            | Priority | Metric | Default Threshold |
            |:---:|:---|:---:|
            | 1st | Mean Cells per Well | >= 1.0 |
            | 2nd | Single Cell Well Rate (1-3) | >= 80% |
            | 3rd | Well Occupancy Rate | >= 90% |
            
            ### Tips
            
            - Ensure green fluorescent labeling for best cell detection
            - Adjust HSV parameters if cells are not detected properly
            - Use Manual Grid mode if automatic well detection fails
            """)
        
        with st.expander("🔧 Troubleshooting"):
            st.markdown("""
            **Cells not detected?**
            - Lower the Saturation Min and Value Min values
            - Adjust Hue range to match your fluorophore
            
            **Wells not detected?**
            - Switch to Manual Grid mode
            - Adjust grid start position and spacing
            
            **Wrong scale?**
            - Measure your scale bar in pixels using an image editor
            - Update Scale Bar Length values in sidebar
            """)


if __name__ == "__main__":
    main()
