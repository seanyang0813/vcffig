import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import path from 'node:path';

export default defineConfig({
  base: './',
  plugins: [react()],
  define: {
    global: 'globalThis',
  },
  resolve: {
    alias: {
      '@vcffig/svg-core': path.resolve(__dirname, '../packages/svg-core/src/index.ts'),
      '@vcffig/vcf-core/react': path.resolve(__dirname, '../packages/vcf-core/src/react.tsx'),
      '@vcffig/vcf-core': path.resolve(__dirname, '../packages/vcf-core/src/index.ts'),
      buffer: 'buffer/',
    },
  },
  build: {
    outDir: 'dist',
    sourcemap: false,
  },
});
