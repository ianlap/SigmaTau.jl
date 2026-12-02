# Install and run

Explorer consists of a browser-based interface and the [`sigmatau`](../guide/cli.md) CLI, which performs all calculations. The desktop app bundles both together. From a checkout of the repository, a Python script serves the interface to a web browser and invokes the CLI backend.

## Desktop app

Release builds are available for macOS (Apple silicon and Intel) and Linux (x86-64):

| System | File | Install |
|:-------|:-----|:--------|
| macOS | `SigmaTau-Explorer-<version>-macos-<arch>.dmg` | Open the image and drag the app to Applications |
| Linux | `.deb` package | Run `sudo apt install ./<file>.deb` |
| Linux | `.AppImage` | Run `chmod +x <file>.AppImage`, then execute it |

The desktop app requires no Julia, Python, or network connection. It occupies just over 100 MB on disk, most of which is the embedded Julia runtime.

On macOS, Gatekeeper blocks the first launch of an unnotarized download. Right-click the app and choose **Open**, then click **Open** again. On macOS 15, attempt to open it once and then allow it under **System Settings > Privacy & Security**, or clear the quarantine attribute from a terminal:

```bash
xattr -dr com.apple.quarantine "/Applications/SigmaTau Explorer.app"
```

On Linux, the AppImage requires FUSE 2 (`sudo dnf install fuse` on Fedora, or `sudo apt install libfuse2` on Ubuntu). Alternatively, run it with `--appimage-extract-and-run`.

## In a browser, from the repository

With Python 3 and a repository checkout, run:

```bash
python3 app/web/serve.py --open
```

The script serves the interface at `http://127.0.0.1:9385` and opens it in the default browser using only the Python standard library.

| Option | Effect |
|:-------|:-------|
| `--open` | Open the Explorer interface in the default browser |
| `--port N` | Serve on port `N` instead of 9385 |
| `--host ADDRESS` | Bind to another address instead of `127.0.0.1` |
| `--fetch-plotly` | Download the Plotly library to `app/web/ui/vendor` and exit |

The server locates the `sigmatau` backend in this order:

1. the executable path in the `SIGMATAU_CLI` environment variable;
2. `cli/build/bin/sigmatau`, produced by the [CLI build](../guide/cli.md#Install);
3. `julia --project=cli -m SigmaTauCLI`, which requires Julia 1.13 or later with the `cli` environment instantiated (`julia --project=cli -e 'using Pkg; Pkg.instantiate()'`).

The third option requires no ahead-of-time build, but every request waits about 30 seconds for Julia to start and compile the program. With the compiled executable, the initial Explorer analysis (four deviations, power spectra, and the noise model for 16384 samples) completes in a fraction of a second.

!!! warning "The script has no access control"
    Anyone who can reach the server address can run `sigmatau` on the host machine, analyze uploaded or simulated records, and start a measurement. Keep the default `--host` address (`127.0.0.1`), which accepts connections only from the local machine, unless you trust every user on the network. When bound to another address, the [Live](live.md) page restricts inputs to the simulator and network instruments so remote requests cannot read local serial ports or files on the host machine.

Plot rendering uses [Plotly](https://plotly.com/javascript/), loaded from a content delivery network unless `--fetch-plotly` has saved a local copy in `app/web/ui/vendor`. Without network access or a local copy, plots will not render.

## Building the desktop app

With the CLI built in `cli/build`, Rust, and the Tauri CLI (`cargo install tauri-cli --version "^2"`), run:

```bash
python3 app/web/serve.py --fetch-plotly    # optional: plots without a network
app/desktop/bundle.sh                      # writes app/desktop/dist/
```

On macOS, this script produces the `.app` bundle along with `.dmg` and `.zip` archives; on Linux, it produces `.deb` and `.AppImage` packages. The Linux build requires the WebKitGTK development packages listed in `app/desktop/README.md`, which also documents macOS code signing and notarization.

To run the desktop app directly from the source tree without bundling, run `cd app/desktop && cargo tauri dev`.
