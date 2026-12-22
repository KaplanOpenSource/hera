import { Box, Stack, Typography } from '@mui/material';
import { ReactNode } from 'react';

// The title sits a quarter of the way down the panel; only the part below the buttons scrolls.
export const HelpPage = ({
  text,
  buttons,
  children,
}: {
  text: string,
  buttons: ReactNode,
  children?: ReactNode,
}) => {
  return (
    <Box
      sx={{
        display: 'grid',
        gridTemplateColumns: 'minmax(0, 1fr)',
        // 32px is the padding above the title and half its height, so its middle is at 25%.
        gridTemplateRows: 'minmax(0, calc(25% - 32px)) auto minmax(120px, 1fr)',
        width: '100%',
        height: '100%',
        boxSizing: 'border-box',
        overflow: 'auto',
      }}
    >
      <Stack alignItems="center" spacing={2} sx={{ gridRow: 2, p: 2 }}>
        <Typography variant="h5">Welcome to Hera</Typography>
        <Typography>{text}</Typography>
        <Stack
          direction="row"
          alignItems="center"
          // One icon size, so the labels start in line; the shared button also sets its label low, undone here.
          sx={{
            '& .MuiButton-startIcon svg.MuiSvgIcon-root.MuiSvgIcon-root': { display: 'block', fontSize: 20 },
            '& .MuiButton-startIcon + span': { marginBottom: '0 !important', lineHeight: '20px' },
          }}
        >
          {buttons}
        </Stack>
      </Stack>
      <Box data-testid="help-scroll" sx={{ gridRow: 3, minHeight: 0, overflow: 'auto', px: 2, pb: 2 }}>
        {children}
      </Box>
    </Box>
  );
};
