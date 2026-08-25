export function isGzipFilename(name) { return /\.gz$/i.test(name); }
export function withoutGzipExtension(name) { return isGzipFilename(name) ? name.slice(0, -3) : name; }
export function isGtfFilename(name) { return /\.gtf$/i.test(withoutGzipExtension(name)); }
