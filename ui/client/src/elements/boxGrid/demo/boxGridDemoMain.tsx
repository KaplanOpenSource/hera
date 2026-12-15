import { StrictMode } from 'react';
import { createRoot } from 'react-dom/client';
import CssBaseline from '@mui/material/CssBaseline';
import { BoxGridDemo } from './BoxGridDemo';

const root = document.getElementById('root');
if (root) {
  createRoot(root).render(
    <StrictMode>
      <CssBaseline />
      <BoxGridDemo />
    </StrictMode>
  );
}
