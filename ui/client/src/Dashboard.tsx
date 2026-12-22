import { Box, Paper, Typography, useTheme } from '@mui/material';
import { useState } from 'react';
import { useParams } from 'react-router-dom';
import { DashboardHeader } from './components/header/DashboardHeader';
import { WelcomeHelp } from './components/help/WelcomeHelp';
import { ProjectLayout } from './components/layout/ProjectLayout';
import { FetchProjects, resolveProjectFromUrl } from './io/FetchProjects';
import { ProjectAutoReload } from './io/ProjectAutoReload';
import { useExplorerPanelStore } from './stores/useExplorerPanelStore';
import { useProjectListStore } from './stores/useProjectListStore';
import { useProjectStore } from './stores/useProjectStore';
import { buildTabKindCss } from './shared/tabKindConfig';

export const Dashboard = () => {
  const { projectName } = useParams<{ projectName: string }>();
  const { getProject } = useProjectStore();
  const dark = useTheme().palette.mode === 'dark';
  const [layoutResetSignal, setLayoutResetSignal] = useState(0);
  const [chatSignal, setChatSignal] = useState(0);
  const { treeCollapsed, setTreeCollapsed } = useExplorerPanelStore();

  const { projectNames } = useProjectListStore();

  const project = getProject();
  // Not while a project loads, so the help does not flash.
  const unknownProject = !!projectName && !resolveProjectFromUrl(projectName, projectNames);
  const showWelcome = projectNames.length === 0 || unknownProject;

  return (<>
    <FetchProjects urlProjectName={projectName} />
    <ProjectAutoReload />
    <Box
      sx={{
        height: '100vh',
        display: 'flex',
        flexDirection: 'column',
      }}
    >
      <DashboardHeader
        onResetLayout={() => {
          setTreeCollapsed(false);
          setLayoutResetSignal(s => s + 1);
        }}
        onOpenChat={() => setChatSignal(s => s + 1)}
      />

      <Box
        sx={{
          flex: 1,
          display: 'flex',
          gap: 1,
          minHeight: 0,
        }}
      >
        {project && (
          <Box sx={{ position: 'relative', flex: 1, height: '100%' }}>
            <style>{buildTabKindCss(dark)}</style>
            <ProjectLayout
              project={project}
              treeCollapsed={treeCollapsed}
              resetSignal={layoutResetSignal}
              chatSignal={chatSignal}
            />
          </Box>
        )}
        {!project && (
          <Paper sx={{ p: 2, height: '100%', overflow: 'auto', flex: 1, minWidth: 0 }}>
            {showWelcome && <WelcomeHelp />}
            {!showWelcome && (
              <Typography>
                No project loaded
              </Typography>
            )}
          </Paper>
        )}
      </Box>
    </Box>
  </>)
}
