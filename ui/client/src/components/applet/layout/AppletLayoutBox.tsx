import { Close } from '@mui/icons-material';
import { Box } from '@mui/material';
import { ReactNode } from 'react';
import { ButtonTooltip } from '../../../elements/ButtonTooltip';
import { BOX_GRID_NO_DRAG_CLASS } from '../../../elements/boxGrid/BoxGrid';

// One box of the layout editor: a dashed frame and its tools show only on hover or focus.
export const AppletLayoutBox = ({
  removeTitle,
  onRemove,
  tools,
  children,
}: {
  // "Remove" for a text, "Hide" for the title and a parameter.
  removeTitle: string,
  onRemove: () => void,
  // More tools shown left of the X.
  tools?: ReactNode,
  children: ReactNode,
}) => {
  return (
    <Box
      sx={{
        position: 'relative',
        height: '100%',
        cursor: 'move',
        outline: '1px dashed transparent',
        outlineOffset: '2px',
        '&:hover, &:focus-within': { outlineColor: theme => theme.palette.text.disabled },
        '&:hover .applet-layout-tools, &:focus-within .applet-layout-tools': { opacity: 1 },
      }}
    >
      {children}
      <Box
        className={`${BOX_GRID_NO_DRAG_CLASS} applet-layout-tools`}
        sx={{
          position: 'absolute',
          top: 0,
          right: 0,
          zIndex: 1,
          display: 'flex',
          alignItems: 'center',
          gap: 0.5,
          opacity: 0,
          cursor: 'auto',
          bgcolor: 'background.paper',
          borderRadius: 1,
          boxShadow: 1,
        }}
      >
        {tools}
        <ButtonTooltip title={removeTitle} aria-label={removeTitle} onClick={onRemove}>
          <Close fontSize="small" />
        </ButtonTooltip>
      </Box>
    </Box>
  );
};
