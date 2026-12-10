import { defineConfig } from 'vite'

// https://vite.dev/config/
export default defineConfig({
  base: '/h2o-co2-nacl-phase-equi/',
  devtools: {
    // Remove this `apply` property to enable devtools for build as well
    apply: 'serve',
  },
})
