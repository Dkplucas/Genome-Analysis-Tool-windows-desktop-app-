# Genome Analysis Suite

A production-level PyQt5 desktop application for bioinformatics sequence analysis, motif search, GC content calculation, and protein translation.

## Features

- **FASTA/FASTQ Support**: Parse and analyze DNA, RNA, and protein sequences
- **Sequence Analysis**: 
  - GC content calculation
  - Sequence length analysis
  - Reverse complement generation
  - Protein translation (genetic code)
- **Motif Search**: Find specific patterns in sequences
- **Results Export**: Export analysis results to Excel (.xlsx)
- **Interactive Dashboard**: Visualize statistics with Plotly charts
- **Batch Processing**: Analyze multiple sequences from files
- **Multi-threaded Processing**: Non-blocking UI for large files

## System Requirements

- **Python**: 3.8+
- **OS**: Windows, macOS, or Linux with PyQt5 support
- **RAM**: 512 MB minimum (2 GB recommended)
- **Disk**: 500 MB for application + dependencies

## Installation

### 1. Clone the Repository
```bash
git clone <repository-url>
cd Deploy
```

### 2. Create Virtual Environment (Recommended)
```bash
# Windows
python -m venv venv
venv\Scripts\activate

# macOS/Linux
python3 -m venv venv
source venv/bin/activate
```

### 3. Install Dependencies
```bash
pip install -r requirements.txt
```

## Usage

### Run from Source
```bash
python genome_analysis_suite.py
```

### Build Standalone Executable
```bash
pip install pyinstaller
pyinstaller --onefile --windowed genome_analysis_suite.py
```

The executable will be created in the `dist/` folder.

## Deployment Steps

### Local Development
1. Install Python 3.8+
2. Create virtual environment
3. Install dependencies: `pip install -r requirements.txt`
4. Run: `python genome_analysis_suite.py`

### Distribution (Windows/macOS/Linux)
1. Build executable with PyInstaller
2. Create installer using NSIS (Windows) or similar tools
3. Distribute the standalone executable

### Docker Deployment (Optional - for servers)
```dockerfile
FROM python:3.9-slim
WORKDIR /app
COPY requirements.txt .
RUN pip install -r requirements.txt
COPY genome_analysis_suite.py .
CMD ["python", "genome_analysis_suite.py"]
```

## Project Structure

```
Deploy/
├── genome_analysis_suite.py      # Main application
├── requirements.txt               # Python dependencies
├── README.md                      # This file
└── build/                         # PyInstaller build artifacts (after build)
    └── dist/                      # Standalone executable (after build)
```

## Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| PyQt5 | ≥5.15.0 | Desktop GUI framework |
| PyQtWebEngine | ≥5.15.0 | HTML/web rendering |
| plotly | ≥5.0.0 | Interactive charts |
| openpyxl | ≥3.0.0 | Excel export |

## API & Data Structures

### Supported File Formats
- **FASTA**: `.fa`, `.fasta`, `.faa`, `.fna`
- **FASTQ**: `.fq`, `.fastq`

### Output Formats
- **Excel**: `.xlsx` with styled results
- **CSV**: Via clipboard or direct export

## Features Guide

### Tab 1: Sequence Input
1. Load FASTA or FASTQ files
2. Or paste sequences directly
3. Configure motif search pattern

### Tab 2: Results Table
- View analysis results
- Filter by sequence ID or metadata
- Click rows to view details

### Tab 3: Sequence Viewer
- Detailed view of selected sequence
- Reverse complement display
- Protein translation viewer
- Motif highlights

### Tab 4: Dashboard
- GC content distribution chart
- Sequence length histogram
- Motif occurrence statistics

## Troubleshooting

### "ModuleNotFoundError: No module named 'PyQt5'"
```bash
pip install -r requirements.txt
```

### GUI Not Displaying on Linux
```bash
sudo apt-get install python3-pyqt5 python3-pyqt5.qtwebengine
```

### Slow Performance with Large Files
- Process in batches of 10,000+ sequences
- Close other applications to free RAM
- Use motif search on filtered results only

## Configuration

Environment variables (optional):
```bash
GENOME_ANALYSIS_DEBUG=1          # Enable debug logging
GENOME_ANALYSIS_THREADS=4        # Set worker threads
```

## Building for Production

### Windows Executable
```bash
pyinstaller --onefile --windowed --icon=icon.ico genome_analysis_suite.py
```

### macOS App Bundle
```bash
pyinstaller --onefile --windowed --osx-bundle-identifier=com.bioinformatics.genomeanalysis genome_analysis_suite.py
```

### Linux AppImage
```bash
pip install appimage-builder
appimage-builder --recipe AppImageBuilder.yml
```

## Development

### Code Style
- Follow PEP 8
- Use type hints for functions
- Document complex algorithms

### Testing
```bash
# Manual testing recommended for GUI applications
python -m pytest tests/ -v
```

### Building Documentation
```bash
pip install sphinx
cd docs/
make html
```

## License

[Specify your license here - MIT, GPL, etc.]

## Contributing

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit changes (`git commit -m 'Add amazing feature'`)
4. Push to branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

## Support

For issues and questions:
- GitHub Issues: [Link to issues]
- Documentation: [Link to wiki/docs]
- Email: [Support email]

## Changelog

### Version 1.0.0
- Initial release
- FASTA/FASTQ parsing
- Sequence analysis tools
- Motif search
- Excel export
- Dashboard visualization

---

**Last Updated**: June 2026  
**Python Version**: 3.8+  
**Status**: Production-Ready
