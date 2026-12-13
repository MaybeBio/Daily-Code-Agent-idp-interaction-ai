import { spawn } from 'node:child_process';
import { fileURLToPath } from 'node:url';

process.env.PLAYWRIGHT_BROWSERS_PATH ??= fileURLToPath(new URL('.cache/browsers', import.meta.url));
const { chromium } = await import('playwright');
const cli = fileURLToPath(new URL('node_modules/@playwright/mcp/cli.js', import.meta.url));
const child = spawn(process.execPath, [cli, '--headless', '--isolated', '--executable-path', chromium.executablePath(), '--output-dir', fileURLToPath(new URL('.cache/browser-output', import.meta.url)), ...process.argv.slice(2)], { stdio: 'inherit', env: process.env });
for (const signal of ['SIGINT', 'SIGTERM']) process.on(signal, () => child.kill(signal));
child.on('error', error => { console.error(error.message); process.exitCode = 1; });
child.on('exit', code => { process.exitCode = code ?? 1; });
