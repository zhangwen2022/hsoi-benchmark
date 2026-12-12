# Tested environment and external runtime

The tested platform is Windows x64, Python 3.10.9. A clean Conda environment can be prepared with `conda create -n hsoi python=3.10.9 pip=22.3.1 setuptools=65.6.3 wheel=0.38.4 numpy=1.23.5 jsonschema=4.17.3 pandas=1.5.3 matplotlib-base=3.7.0`. The direct model uses NumPy, jsonschema and Matplotlib for figures. The external wrapper also needs pandas. Set UTF-8 console encoding for the upstream progress callback and use a headless plotting backend where appropriate.

With those dependencies already installed, an offline source installation can use `python -I -B -X utf8 -m pip install --no-index --no-build-isolation --no-deps --no-cache-dir .` from the unpacked source directory. Confirm dependencies with `python -m pip check`. Package metadata targets Python 3.10. The Windows CoreTrace comparison is a separate setup step.

Obtain the wrapper from the pinned upstream commit and use a matching verified x64 Release CoreTrace build. Place the unmodified `app/deploy/api/pysoltrace.py`, resulting `coretrace_api.dll` and a locally created `runtime.json` in a directory outside the candidate. Build from the upstream sources using a supported C++ toolchain. A headless CMake superproject can add the pinned upstream `coretrace` subdirectory and build the `coretrace_api` target under the upstream license. Compiler and runtime prerequisites may differ by host. [Pinned upstream source](https://github.com/NLR-SolTrace/SolTrace/tree/79b2ca3dfec496506d24ae56055c0d7e240ba368)

```json
{
  "version": "3.4.0",
  "commit": "79b2ca3dfec496506d24ae56055c0d7e240ba368",
  "dll_sha256": "<lowercase SHA-256 of your verified build>"
}
```

The tested DLL SHA-256 is `7d00aaf0f0323728661c11c1ef4528081163b4506cbfd733594d22689868526c`. The wrapper SHA-256 is pinned in the adapter. The DLL checksum protects identification of selected bytes. Verify upstream source and build provenance separately before entering another DLL checksum. The adapter is serial and changes directory temporarily because the pinned wrapper resolves the DLL relative to its working directory. Verify paths before invoking it.
