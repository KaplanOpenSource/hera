import { CssBaseline, ThemeProvider } from '@mui/material';
import { Routes, Route } from 'react-router-dom';
import { SnackbarProvider } from 'notistack';
import { Dashboard } from './Dashboard';
import { ServerReadyGate } from './components/ServerReadyGate';
import { AppletPage } from './components/applet/AppletPage';
import { CrashTest } from './components/error/CrashTest'; // TEMP #1175
import { ErrorCatcher } from './components/error/ErrorCatcher';
import { WorkflowRunPoller } from './components/workflow/WorkflowRunPoller';
import { useAppTheme } from './theme';

export default function App() {
  const theme = useAppTheme();
  return (
    <ThemeProvider theme={theme}>
      <CssBaseline />
      <ErrorCatcher>
        <SnackbarProvider maxSnack={6} anchorOrigin={{ vertical: 'bottom', horizontal: 'right' }}>
          <ServerReadyGate>
            <CrashTest />{/* TEMP #1175 */}
            <WorkflowRunPoller />
            <Routes>
              <Route path="/:projectName/applet/:appletKey" element={<AppletPage />} />
              <Route path="/:projectName/:docId" element={<Dashboard />} />
              <Route path="/:projectName" element={<Dashboard />} />
              <Route path="/" element={<Dashboard />} />
            </Routes>
          </ServerReadyGate>
        </SnackbarProvider>
      </ErrorCatcher>
    </ThemeProvider>
  );
}
