import Box from '@mui/material/Box';
import TextField from '@mui/material/TextField';
import Typography from '@mui/material/Typography';
import { BOX_GRID_NO_DRAG_CLASS } from '../BoxGrid';
import { DemoBoxInfo, DemoBoxKind } from './demoBoxes';

export const DemoBoxContent = ({
  info,
  editable,
}: {
  info: DemoBoxInfo,
  editable: boolean,
}) => {
  let outline = '1px solid transparent';
  let cursor = 'default';
  if (editable) {
    outline = '1px dashed #90a4ae';
    cursor = 'grab';
  }

  return (
    <Box
      sx={{
        height: '100%',
        boxSizing: 'border-box',
        border: outline,
        borderRadius: 1,
        px: 1,
        display: 'flex',
        alignItems: 'center',
        gap: 1,
        overflow: 'hidden',
        bgcolor: 'background.paper',
        cursor,
      }}
    >
      {info.kind === DemoBoxKind.Title && <Typography variant="h6">{info.label}</Typography>}
      {info.kind === DemoBoxKind.Text && <Typography variant="body2" color="text.secondary">{info.label}</Typography>}
      {info.kind === DemoBoxKind.Field && (
        <>
          <Typography variant="body2" sx={{ minWidth: 100 }}>{info.label}</Typography>
          <TextField className={BOX_GRID_NO_DRAG_CLASS} size="small" fullWidth />
        </>
      )}
      {info.kind === DemoBoxKind.Tall && (
        <TextField className={BOX_GRID_NO_DRAG_CLASS} label={info.label} multiline rows={4} fullWidth />
      )}
    </Box>
  );
};
