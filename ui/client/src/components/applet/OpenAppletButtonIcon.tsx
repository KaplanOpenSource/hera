import { OpenInNew, Save } from '@mui/icons-material';
import { Box } from '@mui/material';

// The open applet button's icon, with a small save badge when every click saves first.
export const OpenAppletButtonIcon = ({
  showSaveBadge,
}: {
  showSaveBadge: boolean,
}) => {
  let icon = <OpenInNew />;
  if (showSaveBadge) {
    icon = (
      <Box sx={{ position: 'relative', display: 'inline-flex' }}>
        <OpenInNew />
        {/* Scaled from the main icon's size, whatever that size is. */}
        <Save sx={{ position: 'absolute', right: -4, bottom: -4, transform: 'scale(0.65)', transformOrigin: 'bottom right' }} />
      </Box>
    );
  }
  return icon;
};
