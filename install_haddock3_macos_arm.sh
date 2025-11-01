#!/bin/bash
# install_haddock3_macos_arm.sh
#
# Automated HADDOCK3 installation script for macOS ARM (M1/M2/M3)
# This script works around SSL certificate issues and ARM compatibility problems
#
# Usage:
#   chmod +x install_haddock3_macos_arm.sh
#   ./install_haddock3_macos_arm.sh

set -e  # Exit on any error
set -u  # Exit on undefined variables
set -o pipefail  # Exit on pipe failures

# Save original directory
ORIGINAL_DIR=$(pwd)

# Cleanup function for errors
cleanup() {
    echo ""
    echo "=========================================="
    echo "Installation Failed!"
    echo "=========================================="
    echo "Cleaning up..."
    cd "$ORIGINAL_DIR"
    echo "Please check the error messages above and try again."
    exit 1
}

# Set trap for errors
trap cleanup ERR

echo "=========================================="
echo "HADDOCK3 Installation for macOS ARM"
echo "=========================================="
echo ""

# Check if we're on macOS ARM
if [[ $(uname -s) != "Darwin" ]] || [[ $(uname -m) != "arm64" ]]; then
    echo "WARNING: This script is designed for macOS ARM (M1/M2/M3)"
    echo "Your system: $(uname -s) $(uname -m)"
    read -p "Continue anyway? (y/n) " -n 1 -r
    echo
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        exit 1
    fi
fi

# Check if virtual environment exists
if [ ! -d "venv" ]; then
    echo "ERROR: Virtual environment 'venv' not found"
    echo "Please create it first with: python3 -m venv venv"
    exit 1
fi

# Check if Homebrew is installed
echo "Step 1: Checking for Homebrew..."
if ! command -v brew &> /dev/null; then
    echo "ERROR: Homebrew is not installed"
    echo "Please install Homebrew first: https://brew.sh"
    exit 1
fi
echo "  ✓ Homebrew found"

# Install GCC for libquadmath (required by CNS binary)
echo ""
echo "Step 2: Installing GCC (required for CNS binary)..."
if brew list gcc &> /dev/null; then
    echo "  ✓ GCC already installed"
else
    echo "  Installing GCC via Homebrew (this may take a few minutes)..."
    brew install gcc
    echo "  ✓ GCC installed"
fi

# Activate virtual environment
echo ""
echo "Step 3: Activating virtual environment..."
source venv/bin/activate

# Install SSL certificate fix
echo ""
echo "Step 4: Installing SSL certificate fix..."
if pip show pip-system-certs > /dev/null 2>&1; then
    echo "  ✓ pip-system-certs already installed"
else
    pip install pip-system-certs
    echo "  ✓ pip-system-certs installed"
fi

# Clone HADDOCK3 repository
echo ""
echo "Step 5: Cloning HADDOCK3 repository..."
cd /tmp
rm -rf haddock3  # Remove if exists
git clone https://github.com/haddocking/haddock3.git
cd haddock3

# Download binaries
echo ""
echo "Step 6: Downloading required binaries..."
mkdir -p src/haddock/bin
cd src/haddock/bin

echo "  - Downloading CNS binary (4 MB)..."
if curl -fL "https://surfdrive.surf.nl/files/index.php/s/bYB3xPWf7iwo07X/download" -o cns; then
    chmod +x cns
    echo "    ✓ CNS binary downloaded"
else
    echo "    ✗ Failed to download CNS binary"
    exit 1
fi

echo "  - Downloading haddock-restraints (860 KB)..."
if curl -fL "https://github.com/haddocking/haddock-restraints/releases/download/v0.10.0/haddock-restraints-v0.10.0-aarch64-apple-darwin.tar.gz" -o haddock-restraints.tar.gz; then
    tar -xzf haddock-restraints.tar.gz
    rm haddock-restraints.tar.gz
    chmod +x haddock-restraints
    echo "    ✓ haddock-restraints downloaded"
else
    echo "    ✗ Failed to download haddock-restraints"
    exit 1
fi

cd /tmp/haddock3

# Fix setup.py for ARM compatibility
echo ""
echo "Step 7: Patching setup.py for ARM compatibility..."

# Remove -march=native flag (incompatible with ARM)
sed -i '' 's/"-march=native", //g' setup.py
echo "  ✓ Removed -march=native flag"

# Add binary check to skip download (since we already downloaded them)
if grep -q "Binaries already present" setup.py; then
    echo "  ✓ Binary skip check already present"
else
    # Find the line with target_bin_dir.mkdir and add check after it
    awk '/target_bin_dir\.mkdir\(exist_ok=True, parents=True\)/ {
        print
        print ""
        print "        # Check if binaries already exist"
        print "        cns_binary = Path(target_bin_dir, \"cns\")"
        print "        restraints_binary = Path(target_bin_dir, \"haddock-restraints\")"
        print "        if cns_binary.exists() and restraints_binary.exists():"
        print "            print(\"Binaries already present, skipping download\")"
        print "            return"
        next
    }
    {print}' setup.py > setup.py.tmp && mv setup.py.tmp setup.py
    echo "  ✓ Added binary skip check"
fi

# Install HADDOCK3
echo ""
echo "Step 8: Installing HADDOCK3..."
pip install .

# Verify installation
echo ""
echo "=========================================="
echo "Installation Complete!"
echo "=========================================="
echo ""
echo "HADDOCK3 version:"
haddock3 --version
echo ""
echo "Testing Python import..."
python -c "import haddock; print('✓ HADDOCK3 Python module imported successfully')"
echo ""
echo "Testing CNS binary (critical for docking)..."
python -c "import haddock; import os; cns_path = os.path.join(haddock.__path__[0], 'bin', 'cns'); print(cns_path)" | xargs -I {} bash -c "{} <<< 'stop'" > /dev/null 2>&1
if [ $? -eq 0 ]; then
    echo "✓ CNS binary working correctly"
else
    echo "✗ WARNING: CNS binary test failed"
    echo "  This may indicate missing GCC libraries"
    echo "  Try: brew reinstall gcc"
fi
echo ""
echo "Installation verified successfully!"
echo ""
echo "You can now use HADDOCK3 with:"
echo "  source venv/bin/activate"
echo "  haddock3 --help"
echo ""
echo "Note: GCC libraries (libquadmath) are required for CNS."
echo "If you encounter library errors, run: brew reinstall gcc"
echo ""

# Return to original directory
cd "$ORIGINAL_DIR"
