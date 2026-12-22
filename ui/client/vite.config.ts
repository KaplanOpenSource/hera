/// <reference types="vitest/config" />
import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import { fileURLToPath } from 'url';
import { dirname } from 'path';

const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);

export default defineConfig({
  root: __dirname,
  plugins: [react()],
  server: {
    port: 5173,
    strictPort: true
  },
  build: {
    outDir: 'bundle',
    chunkSizeWarningLimit: 2000,
    rollupOptions: {
      // Keep lazy imports (e.g. geotiff decoders) in the one bundle file.
      output: { inlineDynamicImports: true },
    },
  },
  test: {
    environment: 'jsdom',
    setupFiles: ['./tests/setup.ts'],
    // Bundle MUI once, so each test file does not load its many modules again.
    deps: {
      optimizer: {
        client: {
          enabled: true,
          // List every MUI path that src or tests import, or that path gets a second copy of MUI.
          include: [
            '@mui/icons-material',
            '@mui/material',
            ...['Add', 'Check', 'Delete'].map((name) => `@mui/icons-material/${name}`),
            ...[
              'Box', 'Button', 'CssBaseline', 'FormControlLabel', 'IconButton', 'Paper',
              'Stack', 'Switch', 'TextField', 'Typography', 'colors', 'styles',
            ].map((name) => `@mui/material/${name}`),
            '@mui/x-tree-view',
            '@mui/x-tree-view/SimpleTreeView',
            '@mui/x-tree-view/internals',
          ],
          // Shared with code outside the bundle, so there must be only one copy.
          exclude: ['react', 'react-dom', '@emotion/react', '@emotion/styled', '@emotion/cache'],
        },
      },
    },
    // Cap worker processes: the default is one per CPU (20 here), each a full
    // Node+jsdom fork, which exhausts memory on a loaded machine and hangs it.
    // Two still runs the suite in well under a minute and leaves the machine
    // usable while it runs.
    maxWorkers: 2,
    minWorkers: 1,
  }
});


