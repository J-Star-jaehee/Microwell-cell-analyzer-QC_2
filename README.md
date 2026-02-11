# Microwell Cell Analyzer - QC Web Application

A Streamlit-based web application for automated quality control analysis of single-cell microwell arrays.

![Demo](https://img.shields.io/badge/Demo-Live-green)
![Python](https://img.shields.io/badge/Python-3.8+-blue)
![License](https://img.shields.io/badge/License-MIT-yellow)

## Features

- **Automated Cell Detection**: Detects green fluorescent cells using HSV color space analysis
- **Well Detection**: Automatic (Hough Circle) or manual grid-based well detection
- **QC Evaluation**: Three-tier quality control with customizable thresholds
- **Interactive Visualizations**: Detection overlay, heatmaps, size distributions
- **Excel Reports**: Comprehensive reports with all analysis data
- **Batch Processing**: Analyze multiple images at once

## QC Criteria

| Priority | Metric | Default Threshold |
|:---:|:---|:---:|
| 1st | Mean Cells per Well | >= 1.0 |
| 2nd | Single Cell Well Rate (1-3 cells) | >= 80% |
| 3rd | Well Occupancy Rate | >= 90% |

## Quick Start

### Option 1: Use Online (Recommended)

1. Go to the deployed app URL (provided by your lab)
2. Upload your microwell images
3. Adjust parameters if needed
4. Download the Excel report

### Option 2: Run Locally

```bash
# Clone the repository
git clone https://github.com/YOUR_USERNAME/microwell-analyzer.git
cd microwell-analyzer

# Install dependencies
pip install -r requirements.txt

# Run the app
streamlit run app.py
```

The app will open in your default browser at `http://localhost:8501`

### Option 3: Deploy to Streamlit Cloud (Free)

1. **Create a GitHub Repository**
   ```bash
   # Initialize git repository
   git init
   git add .
   git commit -m "Initial commit"
   
   # Create new repository on GitHub and push
   git remote add origin https://github.com/YOUR_USERNAME/microwell-analyzer.git
   git push -u origin main
   ```

2. **Deploy on Streamlit Cloud**
   - Go to [share.streamlit.io](https://share.streamlit.io)
   - Sign in with GitHub
   - Click "New app"
   - Select your repository and `app.py`
   - Click "Deploy"

3. **Share the URL**
   - Your app will be available at `https://YOUR_APP_NAME.streamlit.app`
   - Share this URL with your lab members

## File Structure

```
microwell-analyzer/
├── app.py                 # Main Streamlit application
├── requirements.txt       # Python dependencies
├── README.md             # This file
└── .streamlit/
    └── config.toml       # Streamlit configuration
```

## Usage Guide

### 1. Upload Images

- Drag and drop microwell images (PNG, JPG, TIFF)
- Multiple files can be processed at once

### 2. Adjust Parameters (Sidebar)

**Scale Settings**
- Measure your scale bar in pixels using ImageJ or similar
- Enter the known physical length (um) and pixel length

**Cell Detection**
- Hue Min/Max: Green color range (default 35-85 for GFP)
- Saturation Min: Lower = detect dimmer cells
- Value Min: Lower = detect darker cells
- Cell Area: Filter by size (in pixels)

**QC Criteria**
- Customize pass/fail thresholds for your experiment

**Well Detection**
- Automatic: Uses Hough Circle Transform
- Manual Grid: Define grid position and spacing manually

### 3. Review Results

- **QC Status**: PASS/FAIL banner with detailed metrics
- **Detection Result**: Image with detected cells and wells
- **Heatmap**: Well occupancy visualization
- **Distributions**: Cell size and per-well distributions

### 4. Download Report

- Click "Download Excel Report" for each image
- Report includes:
  - QC Summary with pass/fail status
  - Individual cell measurements
  - Well-by-well analysis

## Troubleshooting

### Cells not detected?
- Lower Saturation Min and Value Min values
- Adjust Hue range to match your fluorophore
- Check if cells are within the area range

### Wells not detected?
- Switch to Manual Grid mode
- Adjust grid start position (look at image coordinates)
- Check well spacing matches your chip design

### Wrong scale?
- Use ImageJ: Analyze > Set Scale
- Measure your scale bar line in pixels
- Update both um and pixel values

## Technical Details

### Dependencies
- Python 3.8+
- Streamlit 1.31+
- OpenCV 4.9+
- scikit-image 0.22+
- pandas 2.2+
- matplotlib 3.8+

### Cell Detection Algorithm
1. Convert RGB to HSV color space
2. Threshold green channel
3. Morphological operations (open, close)
4. Connected component analysis
5. Filter by area

### Well Detection Algorithm
- **Automatic**: Hough Circle Transform with adaptive parameters
- **Manual**: Grid-based positioning with user-defined spacing

## Support

For issues or feature requests, please contact your lab administrator or create an issue on GitHub.

## License

MIT License - Free for academic and commercial use.
