import { FolderOutlined } from '@mui/icons-material';
import { useNavigate } from 'react-router-dom';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { projectPath } from '../../shared/projectPath';
import { useProjectListStore } from '../../stores/useProjectListStore';
import { DEFAULT_PROJECT } from '../../stores/useProjectStore';

// Goes to the default project, whose help lists the projects; hidden when there is no such project.
export const ChooseProjectButton = () => {
  const { projectNames } = useProjectListStore();
  const navigate = useNavigate();
  const hasDefault = projectNames.some(p => p.name === DEFAULT_PROJECT);

  return (
    <>
      {hasDefault && (
        <ButtonTooltip
          button
          title="Choose project"
          onClick={() => navigate(projectPath(DEFAULT_PROJECT))}
        >
          <FolderOutlined />
        </ButtonTooltip>
      )}
    </>
  );
};
