import { FindInPage } from '@mui/icons-material';
import { Stack } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { detectNotebooks } from '../../io/detectNotebooks';
import { ProjectObj } from '../../objects/ProjectObj';
import { useProjectStore } from '../../stores/useProjectStore';

// Registers the notebooks in the project's files directory that are not tracked yet.
export const DetectNotebooksButton = ({
  onDetected,
}: {
  onDetected?: () => void,
}) => {
  const currProject = useProjectStore(state => state.currProject);
  let filesDir = '';
  if (currProject) {
    filesDir = new ProjectObj(currProject).configDocument?.data.desc.filesDirectory ?? '';
  }

  const detect = async () => {
    if (!currProject) {
      return;
    }
    await detectNotebooks(currProject);
    onDetected?.();
  };

  return (
    <ButtonTooltip
      button
      title="Detect notebooks"
      disabled={!filesDir}
      onClick={detect}
    >
      <Stack direction={'row'} alignItems={'center'} spacing={0.5}>
        <FindInPage fontSize="small" />
      </Stack>
    </ButtonTooltip>
  );
};
