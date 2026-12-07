# Build documentation  

Changes to `docs/`, `zensical.toml`, or the docs workflow on `main` trigger the [GitHub Actions workflow](https://github.com/OpenOmics/metamorph/actions/workflows/docs.yml) to build and deploy the site. In the repository’s **Settings → Pages**, set **Build and deployment → Source** to **GitHub Actions** before the first deployment.

### Installation

Use a dedicated environment for the documentation dependencies.

```bash
# Clone the Repository
git clone https://github.com/OpenOmics/metamorph.git
cd metamorph/
# Create a virtual environment
python3 -m venv venv/docs
# Activate the virtual environment
. venv/docs/bin/activate
# Update pip
python -m pip install --upgrade pip
# Download Dependencies
python -m pip install -r docs/requirements.txt
```

### Preview while editing  
Run the preview server and open `http://localhost:8000/metamorph/`. Zensical rebuilds the site when you save changes.
```bash
# Activate the virtual environment
. venv/docs/bin/activate
# Start serving your documentation
zensical serve
```

### Build static site  
Build the static site into `site/`.
```bash
zensical build
```
