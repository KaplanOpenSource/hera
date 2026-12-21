import { Typography } from '@mui/material';
import { AppletTextSize } from './AppletLayout';
import { AppletInPlaceText } from './AppletInPlaceText';
import { AppletTextItem, VARIANT_OF_SIZE } from './AppletTextItem';

// A text box in the layout editor: it looks as on the page; a click lets the author type in place.
export const AppletTextItemEditor = ({
  text,
  size,
  setText,
}: {
  text: string,
  size: AppletTextSize,
  setText: (text: string) => void,
}) => {
  const variant = VARIANT_OF_SIZE[size] ?? 'body1';

  return (
    <AppletInPlaceText text={text} setText={setText} ariaLabel="Text" placeholder="Text" variant={variant} multiline>
      {text !== '' && <AppletTextItem text={text} size={size} />}
      {text === '' && <Typography variant={variant} color="text.disabled">Text</Typography>}
    </AppletInPlaceText>
  );
};
