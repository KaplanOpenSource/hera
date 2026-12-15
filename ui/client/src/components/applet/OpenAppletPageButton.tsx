import { OpenInNew } from '@mui/icons-material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { appletPath } from '../../shared/projectPath';

const TITLE = 'Open the applet in a new tab';

// Opens the applet page of an applet document in a new browser tab.
export const OpenAppletPageButton = ({
  projectName,
  appletKey,
}: {
  projectName: string,
  // The applet name, or a document id.
  appletKey: string,
}) => {
  const openApplet = () => {
    window.open(appletPath(projectName, appletKey), '_blank');
  };

  return (
    <ButtonTooltip title={TITLE} aria-label={TITLE} onClick={openApplet}>
      <OpenInNew />
    </ButtonTooltip>
  );
};
