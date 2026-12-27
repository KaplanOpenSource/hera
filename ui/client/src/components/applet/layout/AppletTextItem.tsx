import { Typography } from '@mui/material';
import { AppletTextSize } from './AppletLayout';

export const VARIANT_OF_SIZE: { [size: string]: 'body2' | 'body1' | 'h6' } = {
  [AppletTextSize.Small]: 'body2',
  [AppletTextSize.Normal]: 'body1',
  [AppletTextSize.Heading]: 'h6',
};

// A text box of the applet page, in its size, keeping its line breaks.
export const AppletTextItem = ({
  text,
  size,
}: {
  text: string,
  size: AppletTextSize,
}) => {
  return (
    <Typography variant={VARIANT_OF_SIZE[size] ?? 'body1'} sx={{ whiteSpace: 'pre-wrap' }}>
      {text}
    </Typography>
  );
};
