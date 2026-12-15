import { OpenInNew } from '@mui/icons-material';
import { SxProps, Theme } from '@mui/material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { appletPath } from '../../shared/projectPath';

// Opens a workflow document's applet page in a new browser tab.
export const OpenAppletButton = ({
  projectName,
  docId,
  sx,
}: {
  projectName: string,
  docId: string,
  sx?: SxProps<Theme>,
}) => {
  return (
    <ButtonTooltip
      title="Open as applet in a new tab (shows the saved workflow)"
      onClick={() => window.open(appletPath(projectName, docId), '_blank')}
      sx={sx}
    >
      <OpenInNew />
    </ButtonTooltip>
  );
};
