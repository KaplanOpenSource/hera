import { Box, Stack, Typography } from '@mui/material';
import { ReactNode } from 'react';

// The title, text and buttons sit in the middle of the panel; only the part below them scrolls.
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
        // In a short panel the space above shrinks first.
        gridTemplateRows: 'minmax(0, 1fr) auto minmax(120px, 1fr)',
        width: '100%',
        height: '100%',
        boxSizing: 'border-box',
        overflow: 'auto',
      }}
    >
      <Stack alignItems="center" spacing={2} sx={{ gridRow: 2, p: 2 }}>
        <Typography variant="h5">Welcome to Hera</Typography>
        <Typography>{text}</Typography>
        <Stack direction="row" alignItems="center">
          {buttons}
        </Stack>
      </Stack>
      <Box data-testid="help-scroll" sx={{ gridRow: 3, minHeight: 0, overflow: 'auto', px: 2, pb: 2 }}>
        {children}
      </Box>
    </Box>
  );
};
