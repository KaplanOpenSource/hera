import { useProjectListStore } from '../../stores/useProjectListStore';
import { DEFAULT_PROJECT } from '../../stores/useProjectStore';
import { AddProjectButton } from '../header/AddProjectButton';
import { DocumentationButton } from './DocumentationButton';
import { HelpPage } from './HelpPage';
import { ProjectCards } from './ProjectCards';

export const WelcomeHelp = () => {
  const { projectNames } = useProjectListStore();
  const projects = projectNames.filter(p => p.name !== DEFAULT_PROJECT);

  return (
    <HelpPage
      text="Choose a project or create a new one to start."
      buttons={
        <>
          <AddProjectButton />
          <DocumentationButton />
        </>
      }
    >
      {projects.length > 0 && <ProjectCards projects={projects} />}
    </HelpPage>
  );
};
