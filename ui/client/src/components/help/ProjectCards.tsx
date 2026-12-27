import { Box } from '@mui/material';
import { useEffect, useState } from 'react';
import { projectApi } from '../../api/api';
import { ProjectFolder, ProjectName } from '../../shared/types';
import { ProjectCard } from './ProjectCard';

// The projects as cards, in as many columns as fit. The names show at once, the details when they arrive.
export const ProjectCards = ({
  projects,
}: {
  projects: ProjectName[],
}) => {
  const [details, setDetails] = useState<{ [name: string]: ProjectFolder }>({});

  useEffect(() => {
    projectApi.folders().then((data) => {
      const byName: { [name: string]: ProjectFolder } = {};
      for (const folder of (data?.projects ?? []) as ProjectFolder[]) {
        byName[folder.name] = folder;
      }
      setDetails(byName);
    });
  }, []);

  return (
    <Box
      sx={{
        display: 'grid',
        gridTemplateColumns: 'repeat(auto-fit, minmax(min(220px, 100%), 300px))',
        justifyContent: 'center',
        gap: 1.5,
        maxWidth: 1000,
        mx: 'auto',
      }}
    >
      {projects.map(({ name }) => (
        <ProjectCard key={name} name={name} details={details[name]} />
      ))}
    </Box>
  );
};
