import Box from '@mui/material/Box';
import IconButton from '@mui/material/IconButton';
import Add from '@mui/icons-material/Add';

const MARK_CLASS = 'box-grid-insert-mark';

const zoneSx = {
  position: 'absolute',
  left: 0,
  right: 0,
  zIndex: 5,
  [`& .${MARK_CLASS}`]: {
    opacity: 0,
    pointerEvents: 'none',
    transition: 'opacity 120ms',
  },
  [`&:hover .${MARK_CLASS}, &:focus-within .${MARK_CLASS}`]: {
    opacity: 1,
  },
  [`&:hover button.${MARK_CLASS}, &:focus-within button.${MARK_CLASS}`]: {
    pointerEvents: 'auto',
  },
};

// With no boxes there is nothing to hover between, so the mark stays shown.
const shownSx = {
  [`& .${MARK_CLASS}`]: {
    opacity: 1,
  },
  [`& button.${MARK_CLASS}`]: {
    pointerEvents: 'auto',
  },
};

const lineSx = {
  position: 'absolute',
  left: 0,
  right: 0,
  top: '50%',
  height: 2,
  mt: '-1px',
  bgcolor: 'primary.main',
};

const buttonSx = {
  position: 'absolute',
  left: '50%',
  top: '50%',
  transform: 'translate(-50%, -50%)',
  width: 20,
  height: 20,
  p: 0,
  bgcolor: 'background.paper',
  border: '1px solid',
  borderColor: 'primary.main',
  color: 'primary.main',
  '&:hover': {
    bgcolor: 'background.paper',
  },
};

// One thin hover strip between two rows; its "+" asks to add a box at row y.
export const BoxGridInsertZone = ({
  y,
  top,
  height,
  alwaysShown,
  onInsertAt,
}: {
  y: number,
  top: number,
  height: number,
  alwaysShown: boolean,
  onInsertAt: (y: number, anchor: HTMLElement) => void,
}) => {
  let markSx = {};
  if (alwaysShown) {
    markSx = shownSx;
  }

  return (
    <Box data-testid={`box-grid-insert-${y}`} sx={{ ...zoneSx, ...markSx, top, height }}>
      <Box className={MARK_CLASS} sx={lineSx} />
      <IconButton
        className={MARK_CLASS}
        aria-label="Add here"
        sx={buttonSx}
        onClick={(event) => { onInsertAt(y, event.currentTarget); }}
      >
        <Add sx={{ fontSize: 16 }} />
      </IconButton>
    </Box>
  );
};
