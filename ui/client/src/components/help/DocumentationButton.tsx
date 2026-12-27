import { HelpOutline } from '@mui/icons-material';
import { ButtonTooltip } from '../../elements/ButtonTooltip';
import { DOCUMENTATION_URL } from '../../shared/documentationUrl';

export const DocumentationButton = () => {
  return (
    <ButtonTooltip
      button
      title="Documentation"
      onClick={() => window.open(DOCUMENTATION_URL, '_blank')}
    >
      <HelpOutline />
    </ButtonTooltip>
  );
};
