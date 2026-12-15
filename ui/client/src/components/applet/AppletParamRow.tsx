import { Box, TextField, Typography } from '@mui/material';
import { DetailsViewItemSingle } from '../details/DetailsViewItemSingle';
import { isLockedValue } from './appletParams';

// One labelled value of the applet form.
export const AppletParamRow = ({
  label,
  value,
  setValue,
}: {
  label: string,
  value: any,
  setValue: (value: any) => void,
}) => {
  // A reference or an empty (null) value cannot be typed over in an applet.
  const locked = isLockedValue(value) || value === null || value === undefined;

  return (
    <Box role="group" aria-label={label} sx={{ display: 'flex', alignItems: 'center', gap: 2 }}>
      <Typography sx={{ minWidth: '200px', flexShrink: 0 }}>{label}</Typography>
      {locked && <TextField size="small" fullWidth disabled value={String(value)} />}
      {!locked && <DetailsViewItemSingle itemValue={value} setItemValue={setValue} />}
    </Box>
  );
};
