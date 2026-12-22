import { List, ListItemButton, ListItemText, Stack, Typography } from '@mui/material';
import { useNavigate } from 'react-router-dom';
import { projectPath } from '../../shared/projectPath';
import { useProjectListStore } from '../../stores/useProjectListStore';
import { DEFAULT_PROJECT } from '../../stores/useProjectStore';
import { AddProjectButton } from '../header/AddProjectButton';
import { DocumentationButton } from './DocumentationButton';

export const WelcomeHelp = () => {
  const { projectNames } = useProjectListStore();
  const navigate = useNavigate();
  const projects = projectNames.filter(p => p.name !== DEFAULT_PROJECT);

  return (
    <Stack alignItems="center" justifyContent="safe center" spacing={2} sx={{ p: 2, width: '100%', height: '100%', boxSizing: 'border-box', overflow: 'auto' }}>
      <Typography variant="h5">Welcome to Hera</Typography>
      <Typography>Choose a project or create a new one to start.</Typography>
      <Stack direction="row" alignItems="center">
        <AddProjectButton />
        <DocumentationButton />
      </Stack>
      {projects.length > 0 && (
        <List dense sx={{ width: '100%', maxWidth: 360, maxHeight: 300, overflow: 'auto', flexShrink: 0 }}>
          {projects.map(p => (
            <ListItemButton key={p.name} onClick={() => navigate(projectPath(p.name))}>
              <ListItemText primary={p.name} />
            </ListItemButton>
          ))}
        </List>
      )}
    </Stack>
  );
};
