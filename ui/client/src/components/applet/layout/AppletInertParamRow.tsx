import { Typography } from '@mui/material';
import { AppletParamRow } from '../AppletParamRow';
import { AppletInPlaceText } from './AppletInPlaceText';

const noChange = () => {
  return undefined;
};

// A parameter in the layout editor: the label can be typed in place; the value cannot be reached.
export const AppletInertParamRow = ({
  ownName,
  label,
  setLabel,
  value,
}: {
  // The parameter's own name, shown when there is no label.
  ownName: string,
  label: string,
  setLabel: (label: string) => void,
  value: any,
}) => {
  let shown = ownName;
  if (label !== '') {
    shown = label;
  }

  return (
    <AppletParamRow
      label={shown}
      value={value}
      setValue={noChange}
      inertValue
      labelNode={(
        <AppletInPlaceText text={label} setText={setLabel} ariaLabel="Label" placeholder={ownName} variant="body1">
          <Typography>{shown}</Typography>
        </AppletInPlaceText>
      )}
    />
  );
};
