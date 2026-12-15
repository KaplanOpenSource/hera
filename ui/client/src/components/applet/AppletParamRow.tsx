import { Box, TextField, Typography } from '@mui/material';
import { ReactNode } from 'react';
import { DetailsViewItemSingle } from '../details/DetailsViewItemSingle';
import { isLockedValue } from './appletParams';
import { AppletInertBox } from './layout/AppletInertBox';

// One labelled value of the applet form.
export const AppletParamRow = ({
  label,
  value,
  setValue,
  labelNode,
  inertValue = false,
}: {
  label: string,
  value: any,
  setValue: (value: any) => void,
  // Shown instead of the plain label, in the same place and width.
  labelNode?: ReactNode,
  // True in the layout editor: the value cannot be reached.
  inertValue?: boolean,
}) => {
  // A reference or an empty (null) value cannot be typed over in an applet.
  const locked = isLockedValue(value) || value === null || value === undefined;
  const valueField = (
    <>
      {locked && <TextField size="small" fullWidth disabled value={String(value)} />}
      {!locked && <DetailsViewItemSingle itemValue={value} setItemValue={setValue} />}
    </>
  );

  return (
    <Box role="group" aria-label={label} sx={{ display: 'flex', alignItems: 'center', gap: 2 }}>
      {labelNode === undefined && <Typography sx={{ minWidth: '200px', flexShrink: 0 }}>{label}</Typography>}
      {labelNode !== undefined && <Box sx={{ minWidth: '200px', flexShrink: 0 }}>{labelNode}</Box>}
      {inertValue && <AppletInertBox>{valueField}</AppletInertBox>}
      {!inertValue && valueField}
    </Box>
  );
};
