# Aufbau Chemis-tree (Julia)

A small Julia script that draws a “Chemis-tree” version of the **Aufbau / Madelung orbital filling** diagram and renders:

- a **PNG** image, and optionally  
- an animated **GIF** where electrons fill orbitals from 0 → Z.

The script uses a simple Aufbau/Madelung filling order (no known-element exceptions).  
(See the `Z` parameter in the script.)

---

## What this repo contains

- `Aufbau Chemis-tree.jl` — the main script.

---

## Requirements

- **Julia** (recommended: Julia 1.9+)
- Julia packages:
  - `CairoMakie`
  - `Colors`

> The script also uses `Random` and `Base64` (standard library).

---

## Quick start

### 1) Clone the repo and enter it

```bash
git clone <YOUR_REPO_URL>
cd <YOUR_REPO_FOLDER>
```

### 2) Install dependencies

You have two easy options.

#### Option A (simple, uses your global environment)

```bash
julia -e 'using Pkg; Pkg.add(["CairoMakie","Colors"])'
```

#### Option B (recommended, project-local environment)

```bash
julia --project=. -e 'using Pkg; Pkg.activate("."); Pkg.add(["CairoMakie","Colors"])'
```

---

## Run the script

Because the filename contains a space, wrap it in quotes:

```bash
julia "Aufbau Chemis-tree.jl"
```

If you use a local project environment:

```bash
julia --project=. "Aufbau Chemis-tree.jl"
```

---

## Important: edit 2 parameters before running

Open `Aufbau Chemis-tree.jl` and check these:

### 1) Environment activation (optional)

At the very top, the script currently has a line like:

```julia
Pkg.activate("/home/samith/...")
```

That path is machine-specific. On your GitHub repo, you should either:

- **Comment it out**, or
- Replace with a local project activation:

```julia
Pkg.activate(".")
```

### 2) Output folder

By default, outputs are written to a user-specific folder:

```julia
outdir = "/home/samith/..."
```

For GitHub, it’s better to write into the repo (portable), e.g.:

```julia
outdir = "outputs"
```

The script will create the folder automatically.

---

## Outputs

By default the script saves:

- `outputs/aufbau_chemis_tree_electrons.png`
- `outputs/aufbau_chemis_tree_electrons.gif` (if `make_gif = true`)

You can change these via:

- `png_name`
- `gif_name`
- `make_gif`
- `fps`
- `frames_total`

---

## Customize

Inside the `P = (; ... )` parameter block you can edit, for example:

- `Z = 118` — number of electrons to fill (atomic number)
- `title = "Merry Xmas"`
- `banner_text = "Aufbau Chemis-tree"`
- Node colors and electron dot colors
- Layout positions for s/p/d/f blocks
- Background gradient colors

---

## Notes / limitations

- Orbital chart is limited to **n = 1..7** (s/p/d/f blocks arranged as in the script).
- Electron filling uses **pure Madelung (n+ℓ) ordering** with the usual tie-break by smaller `n`.
- Real-world exceptions (e.g., Cr, Cu, etc.) are **not** handled—this is intended as a clean visualization.

---

## Troubleshooting

### “Package ... not found”
Install dependencies as shown above.

### CairoMakie rendering issues
Try switching backend or ensure Cairo is available on your OS. Most Linux installs work out-of-the-box with CairoMakie.

---

## Citation / credit

If you share images or use the script in a public post, credit the repository and author.

---

## License

MIT License (see `LICENSE`).
