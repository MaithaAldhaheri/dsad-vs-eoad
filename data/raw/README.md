# data/raw

Raw data exactly as it was downloaded.

- **Never edit these files.** The download script makes them read-only. If
  something needs fixing, fix it in code.
- Get the files with `pixi run download`, not by hand, so anyone gets the
  same files.
- Where each file comes from and its checksum are in `metadata/`.
- The files are not committed to Git (see `.gitignore`); the download script
  and the checksums are.
